"""
Step 8 - Final comparison: every controller, same physics, same traffic, 3 scenarios.
Ladder (each row adds one idea):
  RF only | Optical only (cold re-acq) | Threshold (step 4) | + latency-aware dual-link (step 5)
  | + prediction (step 6) | + RF-assisted acquisition model (step 7) = final terminal
Run:  python sim/step8_comparison.py   (~1 min)
Out:  results/step8_metrics.json, results/step8_summary.png
"""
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
from step6_predictive import PredictiveSimulator                                # noqa: E402
from step7_rf_assisted_acq import acq_times, aoa_sigma_deg, fused                # noqa: E402

cfg = load_cfg()
K = cfg["acquisition_model"]["derived"]["best_cone_k"]
MEAN_RF = cfg["acquisition_model"]["derived"]["mean_acq_s"]["RF-assisted, calibrated AoA"]
thr = make_threshold_policy(cfg)


def final(env):
    s = PredictiveSimulator(cfg, env, "kalman+bus", "Final (steps 5+6+7)")
    s.reacq_sampler = lambda sim, t: float(acq_times(
        fused(aoa_sigma_deg(sim.env.range_m[min(sim.env.n - 1, int(t / sim.env.dt))])), K, 1, sim.rng)[0])
    s.reacq_full = 2 * MEAN_RF
    return s


RUNS = [
    ("RF only", lambda e: Simulator(cfg, e, lambda s, k: "rf", has_opt=False, name="RF only")),
    ("Optical only", lambda e: Simulator(cfg, e, lambda s, k: "opt", has_rf=False, rf_assisted_acq=False, name="Optical only")),
    ("Threshold (step 4)", lambda e: Simulator(cfg, e, thr, name="Threshold (step 4)")),
    ("Latency-aware (step 5)", lambda e: DualLinkSimulator(cfg, e, make_router(True), name="Latency-aware (step 5)")),
    ("Predictive (step 6)", lambda e: PredictiveSimulator(cfg, e, "kalman+bus", "Predictive (step 6)")),
    ("Final (steps 5+6+7)", final),
]
COLS = [("throughput_Mbps", "Mbps", 1), ("tm.latency_p99_s", "TM p99 ms", 1e3), ("tm.deadline_miss_rate", "TM miss %", 100),
        ("aoi_max_s", "AoI max s", 1), ("bulk.latency_p99_s", "bulk p99 ms", 1e3), ("bulk.deadline_miss_rate", "bulk miss %", 100),
        ("optical_fades", "drops", 1), ("switches", "switches", 1)]


def get(r, key):
    for p in key.split("."):
        r = r[p]
    return r


res = {}
for scen, sp in [(k, v) for k, v in cfg["sim"]["scenarios"].items() if not k.startswith("_")]:
    env = Environment(cfg, event_scale=sp["event_scale"])
    res[scen] = []
    for name, mk in RUNS:
        sim, arr = mk(env), make_traffic(cfg, env)
        sim.count_generated(arr, None)
        res[scen].append(sim.run(arr))
    print(f"\n=== {scen} (event_scale {sp['event_scale']}) ===")
    print(f"{'':24s}" + "".join(f"{c[1]:>12s}" for c in COLS))
    for r in res[scen]:
        print(f"{r['name']:24s}" + "".join(f"{get(r, k) * f:12.2f}" for k, _, f in COLS))
json.dump(res, open(os.path.join(RES, "step8_metrics.json"), "w"), indent=2)

# one summary figure: 4 key metrics x 3 scenarios (RF only left out: off the scale)
scens = list(res)
names = [n for n, _ in RUNS][1:]
fig, axs = plt.subplots(1, 4, figsize=(17, 4.2))
fig.suptitle("Step 8: the whole ladder, every scenario (lower is better)", fontsize=11)
panels = [("tm.latency_p99_s", "Telemetry latency p99 (ms)", 1e3, True), ("tm.deadline_miss_rate", "Telemetry deadline misses (%)", 100, False),
          ("bulk.latency_p99_s", "Bulk latency p99 (ms)", 1e3, True), ("optical_fades", "Laser dropouts", 1, False)]
w = 0.8 / len(names)
colors = ["#d62728", "#888888", "#1f77b4", "#98df8a", "#2ca02c"]
for a, (key, title, f, logy) in zip(axs, panels):
    for i, n in enumerate(names):
        v = [get(next(r for r in res[s] if r["name"] == n), key) * f for s in scens]
        a.bar(np.arange(len(scens)) + i * w, v, w, color=colors[i], label=n)
    a.set_xticks(np.arange(len(scens)) + 0.4 - w / 2); a.set_xticklabels(scens)
    a.set_title(title, fontsize=10); a.grid(alpha=0.3, axis="y")
    if logy:
        a.set_yscale("log")
axs[0].legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(RES, "step8_summary.png"), dpi=130)
print("\nSaved results/step8_metrics.json, step8_summary.png")
