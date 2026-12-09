"""
Step 7 - RF-assisted optical acquisition (novelty 4)
====================================================

The laser beam is ~0.03 mrad wide; the partner's direction is only known to a few degrees after a
cold start or a dropout. So the terminal sweeps a wide "acquisition" laser (1 mrad) in a spiral
until the partner sees it. The smaller the patch of sky to search, the faster this is.

The RF beacon's 2x2 array (step 1) measures the partner's direction (angle of arrival, AoA) to
~0.3 deg. Centring the spiral on the AoA estimate shrinks the search area ~10x in each direction.

  A. AoA accuracy vs range, calibrated (HFSS phase table, 1 deg residual) vs uncalibrated (8 deg)
  B. Monte-Carlo spiral scan: acquisition-time distribution, best search-cone size k*sigma,
     comparison with the simple step-2 estimate
  C. Plug the acquisition model into the step-6 controller and measure what it does to the
     whole terminal: outage per dropout, bulk latency, deadline misses

Run:  python sim/step7_rf_assisted_acq.py        (about 2 minutes)
Out:  results/step7_metrics.json, step7_acquisition.png, step7_system.png
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import RES, Environment, load_cfg, make_traffic  # noqa: E402
from step6_predictive import PredictiveSimulator             # noqa: E402

cfg = load_cfg()
am, ab, ao = cfg["acquisition_model"], cfg["optical"]["acq_beacon"], cfg["aoa"]
B = json.load(open(os.path.join(RES, "design_summary.json")))["B_G_aoa"]
R_MAX = cfg["scenario"]["range_max_m"] if "range_max_m" in cfg["scenario"] else 5e6
STEP = ab["divergence_full_rad"] * ab["scan_overlap_factor"]       # spiral pitch (rad)
DWELL = ab["dwell_time_per_spot_s"]
rng = np.random.default_rng(am["seed"])


# ---------------------------------------------------------------- A. AoA accuracy
def aoa_sigma_deg(range_m, cal_deg=ao["phase_cal_residual_deg"], offaxis_deg=am["offaxis_deg"]):
    """Per-axis AoA error (deg). Noise part grows with range (C/N0 ~ 1/R^2 -> sigma ~ R),
    calibration part is fixed. Same formula as step 1 (design/beacon_design.py)."""
    noise = B["noise_sigma_dphi_deg_worst"] * (np.asarray(range_m) / R_MAX)
    sdphi = np.radians(np.sqrt(noise ** 2 + cal_deg ** 2))
    return np.degrees(sdphi / B["k_d_rad"] / np.cos(np.radians(offaxis_deg)) / np.sqrt(2))


SIG_COLD = ao["cold_start_cone_3sigma_deg"] / 3


# ---------------------------------------------------------------- B. spiral-scan Monte Carlo
def scan_time(rho_deg):
    return np.pi * np.radians(rho_deg) ** 2 / STEP ** 2 * DWELL


def acq_times(sigma_deg, k, n, g=rng):
    """Spiral out from the best-guess direction to radius k*sigma. The partner is found when the
    spiral passes it AND the detection succeeds (prob Pd). Otherwise restart with the cone grown."""
    r = sigma_deg * np.sqrt(g.standard_normal(n) ** 2 + g.standard_normal(n) ** 2)
    t = np.zeros(n)
    rc = k * sigma_deg
    left = np.ones(n, bool)
    while left.any():
        hit = left & (r <= rc) & (g.random(n) < am["detect_prob_per_pass"])
        t[hit] += scan_time(r[hit])
        miss = left & ~hit
        t[miss] += scan_time(rc)
        left = miss
        rc *= am["cone_growth"]
    return t + am["lock_time_s"]


def fused(sig_aoa):
    """Combine RF AoA with the coarse cold-start knowledge (inverse-variance weighting)."""
    if not am["fuse_with_coarse_knowledge"]:
        return sig_aoa
    return 1 / np.sqrt(1 / np.asarray(sig_aoa) ** 2 + 1 / SIG_COLD ** 2)


def best_k(sigma_deg):
    rows = []
    for k in am["k_sweep"]:
        t = acq_times(sigma_deg, k, am["mc_samples"])
        rows.append((k, t.mean(), np.percentile(t, 99)))
    kb = min(rows, key=lambda r: r[1] + 0.1 * r[2])[0]           # mostly mean, a bit of tail
    return kb, rows


def main():
    ranges = np.linspace(1e6, R_MAX, 41)
    sig_cal = aoa_sigma_deg(ranges)
    sig_unc = aoa_sigma_deg(ranges, cal_deg=am["uncalibrated_phase_error_deg"])
    R_REF = 2.75e6                                                 # middle of the step-4..6 run
    cases = {
        "Cold (no RF help)": SIG_COLD,
        "RF-assisted, uncalibrated AoA": float(fused(aoa_sigma_deg(R_REF, am["uncalibrated_phase_error_deg"]))),
        "RF-assisted, calibrated AoA": float(fused(aoa_sigma_deg(R_REF))),
    }
    acq = {}
    print(f"AoA per-axis sigma at {R_REF/1e3:.0f} km (raw -> fused with coarse knowledge): "
          f"calibrated {float(aoa_sigma_deg(R_REF)):.3f} -> {cases['RF-assisted, calibrated AoA']:.3f} deg, "
          f"uncalibrated {float(aoa_sigma_deg(R_REF, am['uncalibrated_phase_error_deg'])):.3f} -> "
          f"{cases['RF-assisted, uncalibrated AoA']:.3f} deg, cold-start knowledge {SIG_COLD:.2f} deg\n")
    print(f"{'case':34s}{'sigma':>7s}{'best k':>7s}{'mean':>8s}{'median':>8s}{'p99':>8s}   (seconds)")
    for name, s in cases.items():
        kb, rows = best_k(s)
        t = acq_times(s, kb, am["mc_samples"])
        acq[name] = dict(sigma_deg=s, best_k=kb, mean_s=float(t.mean()), median_s=float(np.median(t)),
                         p99_s=float(np.percentile(t, 99)), sweep=[list(map(float, r)) for r in rows], samples=t)
        print(f"{name:34s}{s:7.3f}{kb:7.1f}{t.mean():8.3f}{np.median(t):8.3f}{np.percentile(t, 99):8.3f}")
    d = cfg["optical"]["derived"]
    print(f"\nstep-2 estimate (uniform in a 3-sigma cone): cold {d['acq_mean_time_cold_s']} s, RF {d['acq_mean_time_rf_s']} s")
    sp = acq["Cold (no RF help)"]["mean_s"] / acq["RF-assisted, calibrated AoA"]["mean_s"]
    print(f"step-7 speed-up (mean): {sp:.1f}x")

    # ---------------------------------------------------------- C. whole-terminal effect
    def make_sampler(kind):
        def sampler(sim, t):
            if kind == "cold":
                s = SIG_COLD
            else:
                k = min(sim.env.n - 1, int(t / sim.env.dt))
                cal = am["uncalibrated_phase_error_deg"] if kind == "uncal" else ao["phase_cal_residual_deg"]
                s = float(fused(aoa_sigma_deg(sim.env.range_m[k], cal)))
            kb = acq[{"cold": "Cold (no RF help)", "uncal": "RF-assisted, uncalibrated AoA",
                      "cal": "RF-assisted, calibrated AoA"}[kind]]["best_k"]
            return float(acq_times(s, kb, 1, sim.rng)[0])
        return sampler

    variants = [
        ("Cold acquisition (no RF help)", "cold"),
        ("RF-assisted, uncalibrated AoA", "uncal"),
        ("RF-assisted, calibrated AoA (step 7)", "cal"),
        ("Step 6 as delivered (step-2 estimate)", None),
    ]
    system = {}
    NREP = am["system_repeats"]
    keymap = {"cold": "Cold (no RF help)", "uncal": "RF-assisted, uncalibrated AoA", "cal": "RF-assisted, calibrated AoA"}
    for scen, sp_ in [(k, v) for k, v in cfg["sim"]["scenarios"].items() if not k.startswith("_")]:
        env = Environment(cfg, event_scale=sp_["event_scale"])
        out = []
        for name, kind in variants:
            reps = []
            for rep in range(NREP):            # same dropouts, different luck in each re-acquisition
                sim = PredictiveSimulator(cfg, env, "kalman+bus", name)
                sim.rng = np.random.default_rng(1000 + rep)
                if kind is not None:
                    sim.reacq_sampler = make_sampler(kind)
                    sim.reacq_full = 2 * acq[keymap[kind]]["mean_s"]   # controller's E[delay] uses the right mean
                arr = make_traffic(cfg, env)
                sim.count_generated(arr, None)
                r = sim.run(arr)
                bl = [dl - g for c, g, dl, _ in sim.delivered if c == "bulk"]
                reps.append(dict(drops=r["optical_fades"], outage=float((sim.log_active == 0).sum() * env.dt),
                                 bulk_p99=r["bulk"]["latency_p99_s"], bulk_max=float(max(bl)),
                                 bulk_miss=r["bulk"]["deadline_miss_rate"], tm_miss=r["tm"]["deadline_miss_rate"],
                                 aoi_max=r["aoi_max_s"]))
            m = {k: float(np.mean([x[k] for x in reps])) for k in reps[0]}
            m["name"] = name
            m["outage_per_dropout_s"] = m["outage"] / max(1e-9, m["drops"]) if m["drops"] else 0.0
            out.append(m)
        system[scen] = out
        print(f"\n=== scenario {scen} (step-6 controller, Kalman + bus; mean of {NREP} runs) ===")
        print(f"{'':40s}{'drops':>6s}{'outage':>8s}{'/drop':>7s}{'bulk p99':>9s}{'bulk max':>9s}{'bulk miss':>10s}{'TM miss':>8s}{'AoI max':>8s}")
        print(" " * 40 + f"{'':>6s}{'s':>8s}{'s':>7s}{'ms':>9s}{'s':>9s}{'%':>10s}{'%':>8s}{'s':>8s}")
        for r in out:
            print(f"{r['name']:40s}{r['drops']:6.1f}{r['outage']:8.2f}{r['outage_per_dropout_s']:7.2f}"
                  f"{1e3*r['bulk_p99']:9.0f}{r['bulk_max']:9.2f}{100*r['bulk_miss']:10.2f}"
                  f"{100*r['tm_miss']:8.2f}{r['aoi_max']:8.2f}")

    # ---------------------------------------------------------- save
    js = {"aoa_sigma_vs_range": {"range_km": (ranges / 1e3).tolist(), "calibrated_deg": sig_cal.tolist(),
                                 "uncalibrated_deg": sig_unc.tolist()},
          "acquisition": {k: {kk: vv for kk, vv in v.items() if kk != "samples"} for k, v in acq.items()},
          "speed_up_mean": sp, "system": system}
    json.dump(js, open(os.path.join(RES, "step7_metrics.json"), "w"), indent=2)

    # ---------------------------------------------------------- plots
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.4))
    ax[0].plot(ranges / 1e3, sig_cal, label="calibrated (HFSS phase table, 1 deg residual)")
    ax[0].plot(ranges / 1e3, sig_unc, label="uncalibrated (8 deg phase errors)")
    ax[0].axhline(SIG_COLD, color="k", ls="--", lw=0.8, label="cold-start knowledge (no RF)")
    ax[0].set_xlabel("range (km)"); ax[0].set_ylabel("direction error, 1-sigma per axis (deg)")
    ax[0].set_title("A. How well the RF beacon points the laser"); ax[0].legend(fontsize=7); ax[0].set_ylim(0, 2.3)
    for name, c in zip(acq, ["k", "#ff7f0e", "#2ca02c"]):
        sw = np.array(acq[name]["sweep"])
        ax[1].plot(sw[:, 0], sw[:, 1], "o-", color=c, label=f"{name} (best k={acq[name]['best_k']})")
    ax[1].set_yscale("log"); ax[1].set_xlabel("scan cone radius (multiples of sigma)")
    ax[1].set_ylabel("mean acquisition time (s)"); ax[1].set_title("B. Best search-cone size")
    ax[1].legend(fontsize=7)
    bins = np.logspace(-1.2, 2, 60)
    for name, c in zip(acq, ["k", "#ff7f0e", "#2ca02c"]):
        ax[2].hist(acq[name]["samples"], bins=bins, histtype="step", density=True, color=c,
                   label=f"{name}: mean {acq[name]['mean_s']:.2f} s")
    ax[2].set_xscale("log"); ax[2].set_xlabel("acquisition time (s)"); ax[2].set_ylabel("probability density")
    ax[2].set_title("B. Acquisition-time distribution"); ax[2].legend(fontsize=7)
    for a in ax:
        a.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(os.path.join(RES, "step7_acquisition.png"), dpi=140)

    labels = ["Cold\n(no RF)", "RF, uncal.\nAoA", "RF, cal.\nAoA (step 7)", "Step 6\n(step-2 est.)"]
    colors = ["k", "#ff7f0e", "#2ca02c", "#bbbbbb"]
    fig, axs = plt.subplots(1, 4, figsize=(16, 4))
    fig.suptitle("Step 7: what faster re-acquisition does to the whole terminal (harsh scenario, step-6 controller, mean of 10 runs)", fontsize=11)
    res = system["harsh"]
    panels = [([r["outage_per_dropout_s"] for r in res], "Laser outage per dropout (s)", True),
              ([r["bulk_max"] for r in res], "Worst bulk-file latency (s)", True),
              ([100 * r["bulk_miss"] for r in res], "Bulk deadline misses (%)", False),
              ([r["aoi_max"] for r in res], "Telemetry worst AoI (s)", False)]
    for a, (v, t, logy) in zip(axs, panels):
        a.bar(range(4), v, color=colors); a.set_xticks(range(4)); a.set_xticklabels(labels, fontsize=8)
        a.set_title(t, fontsize=10); a.grid(alpha=0.3, axis="y")
        if logy:
            a.set_yscale("log")
    axs[1].axhline(cfg["sim"]["traffic"]["bulk"]["deadline_s"], color="r", ls="--", lw=0.8)
    fig.tight_layout(); fig.savefig(os.path.join(RES, "step7_system.png"), dpi=140)
    print("\nSaved results/step7_metrics.json, step7_acquisition.png, step7_system.png")


if __name__ == "__main__":
    main()
