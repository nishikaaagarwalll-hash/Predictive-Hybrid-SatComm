"""
Step 6 - Predictive handover (make-before-break)
================================================

Step 5 showed that the P(loss) term cannot help if the controller only looks at the jitter it
sees *now*: a vibration event knocks the laser out within one 10 ms sample. Step 6 therefore
FORECASTS the jitter sigma over the next 0.5 s and acts before the fade:

  forecast sources
    a) Kalman filter on the excess jitter (decay model from step 3). Catches the event as soon as
       it starts and predicts how long the ringing lasts -> stops the laser coming back too early
       and fading again.
    b) Bus event schedule. Thruster firings and momentum dumps are commanded, so the spacecraft
       can warn the terminal ~2 s ahead (75 % of events here; the rest are surprises).

  actions (make-before-break)
    1) Rate back-off: pick the highest laser data rate whose fade probability over the horizon
       is below 0.1 %. A lower rate needs less power, so the same pointing error no longer
       breaks the link (2.5 -> 0.1 Gbps buys ~14 dB).
    2) Telemetry moves to RF BEFORE the risky moment (the step-5 E[delay] router with the
       forecast sigma), so nothing urgent is in flight on the laser when it shakes.

Compared: threshold (step 4), latency-aware dual-link (step 5), step 6 with Kalman only,
step 6 with Kalman + bus schedule, and an oracle that knows the future (upper bound).

Run:  python sim/step6_predictive.py           (about 2 minutes)
Out:  results/step6_metrics.json, results/step6_comparison.png, results/step6_timeline.png
"""
import csv
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (RES, DualLinkSimulator, Environment, Simulator, load_cfg,  # noqa: E402
                    make_router, make_threshold_policy, make_traffic)

cfg = load_cfg()
pp = cfg["sim"]["predictive_policy"]
kf_cfg, bus = pp["kalman"], pp["bus_schedule"]
J = cfg["jitter"]


def event_onsets(env):
    """Event start times (sim clock) from the step-3 event flag."""
    t, f = [], []
    with open(os.path.join(RES, "step3_jitter_20Hz.csv")) as fh:
        for row in csv.DictReader(fh):
            t.append(float(row["t_s"])); f.append(int(float(row["event"])))
    t, f = np.array(t) - t[0], np.array(f)
    on = t[1:][(f[1:] == 1) & (f[:-1] == 0)]
    on = on[on < env.t[-1]]
    if getattr(env, "shift_s", 0):
        on = np.sort((on + env.shift_s) % (env.n * env.dt))
    return on


def bus_announcements(env):
    rng = np.random.default_rng(bus["seed"])
    ann = []
    for t_on in event_onsets(env):
        if rng.random() < bus["scheduled_fraction"]:
            ann.append(t_on + rng.uniform(-1, 1) * bus["timing_uncertainty_s"])
    return np.array(ann)


class PredictiveSimulator(DualLinkSimulator):
    """Step-5 dual-link controller + sigma forecast + rate back-off. mode: kalman | kalman+bus | oracle"""

    def __init__(self, cfg, env, mode, name):
        super().__init__(cfg, env, make_router(True), name=name,
                         sigma_smoothing_s=cfg["sim"]["latency_policy"]["sigma_smoothing_s"])
        self.mode = mode
        self.H = int(round(pp["horizon_s"] / env.dt))
        self.q = self.q                                            # queues from parent
        self.quiet = J["derived"]["sigma_quiet_rad"]
        self.a = np.exp(-env.dt / J["events"]["decay_s"])
        self.x, self.P = 0.0, kf_cfg["meas_noise_rad"] ** 2         # KF state: excess sigma
        self.peak = J["derived"]["sigma_event_peak_rad"]           # learned largest event sigma
        self.ann = bus_announcements(env) if mode == "kalman+bus" else np.array([])
        self.meas_rng = np.random.default_rng(cfg["sim"]["seed"] + 21)
        self.fc_log = np.zeros(env.n)
        self.announced = len(self.ann)

    def _kalman(self, k):
        z_sig = self.env.sigma[max(0, k - kf_cfg["sensor_delay_steps"])]   # sensor + processing latency
        R = kf_cfg["meas_noise_rad"] ** 2 + (kf_cfg["meas_noise_frac"] * z_sig) ** 2
        z = z_sig * (1 + kf_cfg["meas_noise_frac"] * self.meas_rng.standard_normal()) - self.quiet
        self.x, self.P = self.a * self.x, self.a ** 2 * self.P + kf_cfg["process_noise_rad"] ** 2
        K = self.P / (self.P + R)
        self.x, self.P = self.x + K * (z - self.x), (1 - K) * self.P
        self.peak = max(self.peak, self.quiet + self.x)
        return self.quiet + max(self.x, 0) + 2 * np.sqrt(self.P)   # upper bound (decaying -> max is now)

    def forecast(self, k):
        if self.mode == "oracle":
            return float(self.env.sigma[k:k + self.H + 1].max())
        s = self._kalman(k)
        if self.ann.size:
            t = self.env.t[k]
            u = bus["timing_uncertainty_s"]
            lo, hi = self.ann - u - bus["pre_arm_s"], self.ann + u
            if np.any((lo <= t) & (hi >= t)):     # inside the warned window (rate change is instant)
                s = max(s, self.peak)
        return s

    def choose_opt_rate(self, k):
        env = self.env
        self.sig_fc = self.forecast(k)
        self.fc_log[k] = self.sig_fc
        rmax = env.opt_rate[k]
        if rmax <= 0:
            return 0.0, 0.0
        cands = [r for r in env.rates if r <= rmax]
        for r in sorted(cands, reverse=True):
            m = env.prx_dBm[k] - env.preq_dBm(r)
            p = env.p_fade(self.sig_fc, m)
            if 1 - (1 - p) ** self.H < pp["p_target"]:
                return r, m
        r = cands[0]
        return r, env.prx_dBm[k] - env.preq_dBm(r)

    def risk_sigma(self, k):
        return self.sig_fc


def main():
    threshold = make_threshold_policy(cfg)
    runs = [
        ("Threshold (step 4)", lambda env: Simulator(cfg, env, threshold, name="Threshold (step 4)")),
        ("Latency-aware dual-link (step 5)", lambda env: DualLinkSimulator(cfg, env, make_router(True), name="Latency-aware dual-link (step 5)")),
        ("Predictive: Kalman only", lambda env: PredictiveSimulator(cfg, env, "kalman", "Predictive: Kalman only")),
        ("Predictive: Kalman + bus schedule", lambda env: PredictiveSimulator(cfg, env, "kalman+bus", "Predictive: Kalman + bus schedule")),
        ("Oracle (knows the future)", lambda env: PredictiveSimulator(cfg, env, "oracle", "Oracle (knows the future)")),
    ]

    all_results, sims = {}, {}
    for scen, sp in [(k, v) for k, v in cfg["sim"]["scenarios"].items() if not k.startswith("_")]:
        env = Environment(cfg, event_scale=sp["event_scale"])
        results = []
        for name, mk in runs:
            arr = make_traffic(cfg, env)
            sim = mk(env)
            sim.count_generated(arr, None)
            print(f"[{scen}] running {name} ...", flush=True)
            results.append(sim.run(arr))
            sims[(scen, name)] = sim
        all_results[scen] = results
        print(f"\n=== scenario: {scen} (event_scale {sp['event_scale']}) ===")
        print(f"{'':35s}{'fades':>6s}{'thruput':>8s}{'laser':>7s}{'TM p99':>8s}{'TM miss':>8s}{'AoI max':>8s}{'bulk mean':>10s}{'bulk p99':>9s}{'bulk miss':>10s}")
        print(" " * 35 + f"{'':>6s}{'Mbps':>8s}{'Gbps':>7s}{'ms':>8s}{'%':>8s}{'s':>8s}{'ms':>10s}{'ms':>9s}{'%':>10s}")
        for r in results:
            g = r.get("mean_opt_rate_Gbps")
            print(f"{r['name']:35s}{r['optical_fades']:6d}{r['throughput_Mbps']:8.1f}{'' if g is None else f'{g:7.2f}':>7s}"
                  f"{1e3*r['tm']['latency_p99_s']:8.1f}{100*r['tm']['deadline_miss_rate']:8.2f}{r['aoi_max_s']:8.2f}"
                  f"{1e3*r['bulk']['latency_mean_s']:10.1f}{1e3*r['bulk']['latency_p99_s']:9.0f}{100*r['bulk']['deadline_miss_rate']:10.2f}")
        print()

    json.dump(all_results, open(os.path.join(RES, "step6_metrics.json"), "w"), indent=2)

    # ---- comparison plot ----
    labels = ["Threshold\n(step 4)", "LA dual\n(step 5)", "Predictive\nKalman", "Predictive\nKalman+bus", "Oracle"]
    colors = ["#888888", "#1f77b4", "#98df8a", "#2ca02c", "#d9d9d9"]
    scens = [k for k in cfg["sim"]["scenarios"] if not k.startswith("_")]
    fig, axs = plt.subplots(len(scens), 4, figsize=(16, 3.3 * len(scens)))
    fig.suptitle("Step 6 predictive handover vs steps 4 and 5 (lower is better)", fontsize=11)
    for row, scen in zip(axs, scens):
        res = all_results[scen]
        panels = [
            ([r["optical_fades"] for r in res], "Laser dropouts (count)", False),
            ([1e3 * r["bulk"]["latency_p99_s"] for r in res], "Bulk latency p99 (ms)", True),
            ([r["aoi_max_s"] for r in res], "Telemetry worst AoI (s)", False),
            ([1e3 * r["tm"]["latency_p99_s"] for r in res], "Telemetry latency p99 (ms)", False),
        ]
        for a, (v, title, logy) in zip(row, panels):
            a.bar(range(len(v)), v, color=colors)
            a.set_xticks(range(len(v))); a.set_xticklabels(labels, fontsize=7)
            a.set_title(f"[{scen}] {title}", fontsize=9); a.grid(alpha=0.3, axis="y")
            if logy:
                a.set_yscale("log")
    fig.tight_layout(); fig.savefig(os.path.join(RES, "step6_comparison.png"), dpi=130)

    # ---- timeline: harsh scenario, around a bus-announced event that faded in step 5 ----
    scen = "harsh"
    env = Environment(cfg, event_scale=cfg["sim"]["scenarios"][scen]["event_scale"])
    s5 = sims[(scen, "Latency-aware dual-link (step 5)")]
    s6 = sims[(scen, "Predictive: Kalman + bus schedule")]
    ann = bus_announcements(env)
    fade5 = env.t[np.where(np.diff(s5.log_active) == -1)[0] + 1]
    pick = next((f for f in fade5 if np.any(np.abs(ann - f) < 1.0)), fade5[0] if fade5.size else env.t[int(np.argmax(env.sigma))])
    t0, t1 = pick - 3, pick + 4
    m = (env.t >= t0) & (env.t <= t1)
    fig, ax = plt.subplots(3, 1, figsize=(11, 7.5), sharex=True)
    ax[0].plot(env.t[m], env.sigma[m] * 1e6, lw=0.9, label="true jitter sigma")
    ax[0].plot(env.t[m], s6.fc_log[m] * 1e6, lw=0.9, ls="--", label="step 6 forecast (Kalman + bus warning)")
    for a_t in ann[(ann > t0) & (ann < t1)]:
        ax[0].axvline(a_t, color="orange", lw=0.8)
        ax[0].text(a_t, ax[0].get_ylim()[1] * 0.45, " bus: event\n expected here", fontsize=7, color="orange")
    ax[0].set_ylabel("urad"); ax[0].legend(fontsize=7, loc="upper right")
    ax[0].set_title(f"Make-before-break around one vibration event ({scen} scenario)")
    ax[1].plot(env.t[m], s5.rate_log[m] * (s5.log_active[m] == 1) / 1e9, drawstyle="steps-post", color="#1f77b4", label="step 5 (0 = laser lost)")
    ax[1].plot(env.t[m], s6.rate_log[m] * (s6.log_active[m] == 1) / 1e9, drawstyle="steps-post", color="#2ca02c", label="step 6")
    ax[1].set_ylabel("laser rate in use (Gbps)"); ax[1].legend(fontsize=7)
    for s, lab, c in [(s5, "step 5", "#1f77b4"), (s6, "step 6", "#2ca02c")]:
        d = [(g, dl - g) for cl, g, dl, _ in s.delivered if cl == "bulk" and t0 <= g <= t1]
        if d:
            g, lat = zip(*d)
            ax[2].semilogy(g, np.array(lat) * 1e3, ".", ms=4, color=c, label=lab)
    ax[2].set_ylabel("bulk file latency (ms)"); ax[2].set_xlabel("time (s)"); ax[2].legend(fontsize=7)
    for a in ax:
        a.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(os.path.join(RES, "step6_timeline.png"), dpi=140)
    print("Saved results/step6_metrics.json, step6_comparison.png, step6_timeline.png")


if __name__ == "__main__":
    main()
