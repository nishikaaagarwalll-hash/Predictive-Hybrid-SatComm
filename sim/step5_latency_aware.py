"""
Step 5 - Latency-aware controller (novelty 1) and traffic-class dual-link scheduling (novelty 2)
===============================================================================================

Instead of asking "is the signal above X dB?" (step 4), the controller asks
"which link gets this data there SOONEST, on average?":

    E[delay] = queue wait + transmission time + propagation
               + P(loss) x (re-acquisition time + retransmission timeout)

    P(loss) = 1 - (1 - p)^n,  p = step-2 fade formula exp(-theta_th^2 / 2 sigma^2) per 10 ms,
              sigma = fine-pointing sensor residual (step 3), n = 10 ms slots the packet needs.

Controllers compared (same physics, same traffic as step 4):
  1-3  RF only / Optical only / Fixed threshold        (step 4 baselines, single FIFO)
  4    Threshold + priority queue                       (telemetry jumps the queue; isolates that effect)
  5    Latency-aware switch                             (one link at a time, picks the link with the
                                                         lowest deadline-normalised E[delay])
  6    Latency-aware dual-link   <- the step 5 design   (both links at once: bulk on the laser, each
                                                         telemetry packet on whichever link has the
                                                         lower E[delay], re-decided every 10 ms)
  7    Dual-link without the risk term                  (ablation: P(loss) set to 0, so it only
                                                         reacts once the laser is actually lost)

Run:  python sim/step5_latency_aware.py          (about 2-3 minutes)
Out:  results/step5_metrics.json, results/step5_comparison.png, results/step5_timeline.png
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (RES, DualLinkSimulator, Environment, Simulator, expected_delay,  # noqa: E402
                    load_cfg, make_router, make_threshold_policy, make_traffic)

cfg = load_cfg()
lp = cfg["sim"]["latency_policy"]
tr = cfg["sim"]["traffic"]
DL_TM, DL_BULK = tr["telemetry"]["deadline_s"], tr["bulk"]["deadline_s"]
TM_SIZE = tr["telemetry"]["size_bytes"]


def priority(sim, link):
    return [sim.queues["tm"], sim.queues["bulk"]]


def latency_switch(sim, k):
    """One link at a time. Cost of a link = sum over classes of E[delay]/deadline."""
    st = sim.__dict__.setdefault("_la", {"sig": None})
    env = sim.env
    a = env.dt / lp["sigma_smoothing_s"]
    st["sig"] = env.sigma[k] if st["sig"] is None else (1 - a) * st["sig"] + a * env.sigma[k]
    tm_b = sum(p.left for p in sim.queues["tm"])
    bk_b = sum(p.left for p in sim.queues["bulk"])
    cost = {}
    for link in ("opt", "rf"):
        c = expected_delay(sim, k, link, tm_b, TM_SIZE, st["sig"]) / DL_TM
        if bk_b > 0:
            c += expected_delay(sim, k, link, tm_b, bk_b, st["sig"]) / DL_BULK
        if link != sim.active:
            c += sim.switch_delay / DL_TM
        cost[link] = c
    other = "rf" if sim.active == "opt" else "opt"
    if sim.active not in ("opt", "rf"):
        return min(cost, key=cost.get)
    return other if cost[other] < (1 - lp["switch_hysteresis"]) * cost[sim.active] else sim.active


threshold = make_threshold_policy(cfg)
runs = [
    ("RF only", "single", dict(policy=lambda s, k: "rf", has_opt=False)),
    ("Optical only", "single", dict(policy=lambda s, k: "opt", has_rf=False, rf_assisted_acq=False)),
    ("Threshold (step 4)", "single", dict(policy=threshold)),
    ("Threshold + priority", "single", dict(policy=threshold, scheduler=priority)),
    ("Latency-aware switch", "single", dict(policy=latency_switch, scheduler=priority)),
    ("Latency-aware dual-link", "dual", dict(router=make_router(True))),
    ("Dual-link, no risk term", "dual", dict(router=make_router(False))),
]

all_results, sims = {}, {}
for scen, sp in [(k, v) for k, v in cfg["sim"]["scenarios"].items() if not k.startswith("_")]:
    env = Environment(cfg, event_scale=sp["event_scale"])
    results = []
    for name, kind, kw in runs:
        arr = make_traffic(cfg, env)
        if kind == "single":
            kw = dict(kw)
            pol = kw.pop("policy")
            sim = Simulator(cfg, env, pol, name=name, **kw)
        else:
            sim = DualLinkSimulator(cfg, env, kw["router"], name=name,
                                    sigma_smoothing_s=lp["sigma_smoothing_s"])
        sim.count_generated(arr, None)
        print(f"[{scen}] running {name} ...", flush=True)
        results.append(sim.run(arr))
        sims[(scen, name)] = sim
    all_results[scen] = results

    print(f"\n=== scenario: {scen} (event_scale {sp['event_scale']}) ===")
    print(f"{'':26s}{'thruput':>8s}{'TM mean':>9s}{'TM p99':>9s}{'TM miss':>8s}{'bulk mean':>10s}{'bulk miss':>10s}{'AoI':>7s}{'AoI max':>8s}{'sw':>6s}{'TM->RF':>7s}")
    print(" " * 26 + f"{'Mbps':>8s}{'s':>9s}{'s':>9s}{'%':>8s}{'s':>10s}{'%':>10s}{'s':>7s}{'s':>8s}{'':>6s}{'%':>7s}")
    for r in results:
        rf = r.get("tm_via_rf_share")
        print(f"{r['name']:26s}{r['throughput_Mbps']:8.1f}{r['tm']['latency_mean_s']:9.3f}{r['tm']['latency_p99_s']:9.3f}"
              f"{100*r['tm']['deadline_miss_rate']:8.2f}{r['bulk']['latency_mean_s']:10.3f}{100*r['bulk']['deadline_miss_rate']:10.2f}"
              f"{r['aoi_mean_s']:7.3f}{r['aoi_max_s']:8.2f}{r['switches']:6d}{'' if rf is None else f'{100*rf:7.1f}'}")
    print()

json.dump(all_results, open(os.path.join(RES, "step5_metrics.json"), "w"), indent=2)

# ---- plots: stressed + harsh scenarios, hybrid controllers only (RF-only is off the scale) ----
labels = ["Optical\nonly", "Threshold\n(step 4)", "Threshold\n+priority", "LA\nswitch", "LA\ndual-link", "Dual, no\nrisk term"]
colors = ["#d62728", "#888888", "#aaaaaa", "#9ecae1", "#1f77b4", "#c6dbef"]
fig, axs = plt.subplots(2, 4, figsize=(16, 7.6))
fig.suptitle("Step 5 vs step 4 baselines (lower is better except throughput)", fontsize=11)
for row, scen in zip(axs, ("stressed", "harsh")):
    res = [r for r in all_results[scen] if r["name"] != "RF only"]
    panels = [
        ([r["tm"]["latency_p99_s"] * 1e3 for r in res], "Telemetry latency p99 (ms)", True),
        ([100 * r["tm"]["deadline_miss_rate"] for r in res], "Telemetry deadline misses (%)", False),
        ([r["aoi_max_s"] for r in res], "Telemetry worst AoI (s)", True),
        ([r["bulk"]["latency_mean_s"] * 1e3 for r in res], "Bulk latency mean (ms)", True),
    ]
    for a, (v, title, logy) in zip(row, panels):
        a.bar(range(len(v)), v, color=colors)
        a.set_xticks(range(len(v))); a.set_xticklabels(labels, fontsize=7)
        a.set_title(f"[{scen}] {title}", fontsize=9); a.grid(alpha=0.3, axis="y")
        if logy:
            a.set_yscale("log")
fig.tight_layout(); fig.savefig(os.path.join(RES, "step5_comparison.png"), dpi=140)

# ---- timeline around the worst fade: threshold vs dual-link telemetry latency ----
env = Environment(cfg, event_scale=cfg["sim"]["scenarios"]["harsh"]["event_scale"])
th, du = sims[("harsh", "Threshold (step 4)")], sims[("harsh", "Latency-aware dual-link")]
fade_k = int(np.argmax(env.sigma))
t0, t1 = env.t[fade_k] - 3, env.t[fade_k] + 6
fig, ax = plt.subplots(3, 1, figsize=(11, 7), sharex=True)
m = (env.t >= t0) & (env.t <= t1)
ax[0].plot(env.t[m], env.sigma[m] * 1e6, lw=0.8)
ax[0].set_ylabel("jitter sigma (urad)"); ax[0].set_title("Biggest vibration event, harsh scenario")
for s, lab, c in [(th, "threshold (step 4)", "#888"), (du, "latency-aware dual-link", "#1f77b4")]:
    ax[1].plot(env.t[m], s.log_active[m] + (0.04 if c == "#888" else 0), drawstyle="steps-post", color=c, label=lab)
    d = [(g, dl - g) for cl, g, dl, _ in s.delivered if cl == "tm" and t0 <= g <= t1]
    if d:
        g, lat = zip(*d)
        ax[2].semilogy(g, np.array(lat) * 1e3, ".", ms=3, color=c, label=lab)
ax[1].set_yticks([-1, 0, 1]); ax[1].set_yticklabels(["none", "RF / laser down", "laser"])
ax[1].legend(fontsize=7)
ax[2].axhline(DL_TM * 1e3, color="r", ls="--", lw=0.8, label="deadline")
ax[2].set_ylabel("telemetry latency (ms)"); ax[2].set_xlabel("time packet was created (s)"); ax[2].legend(fontsize=7)
for a in ax:
    a.grid(alpha=0.3)
fig.tight_layout(); fig.savefig(os.path.join(RES, "step5_timeline.png"), dpi=140)
print("Saved results/step5_metrics.json, step5_comparison.png, step5_timeline.png")
