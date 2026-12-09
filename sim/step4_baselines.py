"""
Step 4 - Baseline controllers (what the latency-aware controller will be compared against)
=========================================================================================

  rf_only       : always RF (S-band fallback link from steps 1-2). Never fades, very slow.
  optical_only  : always laser. Fast, but after a fade it has no RF beacon, so it re-acquires
                  from the cold 3-degree cone (step 2: up to 13.5 s).
  threshold     : classic hybrid. Uses optical while the *measured* margin is above a fixed
                  threshold, drops to RF when it falls below (with hysteresis), RF-assisted
                  re-acquisition (step 1 AoA -> up to 1.4 s).

All three share the same physics (Environment) and the same traffic, and all use one FIFO
queue for all traffic (no traffic classes yet - that is novelty 2 in a later step).

Run:  python sim/step4_baselines.py
Out:  results/step4_metrics.json, results/step4_comparison.png, results/step4_timeline.png
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import RES, Environment, Simulator, load_cfg, make_threshold_policy, make_traffic  # noqa: E402

cfg = load_cfg()
tp = cfg["sim"]["threshold_policy"]


def rf_only(sim, k):
    return "rf"


def optical_only(sim, k):
    return "opt"


threshold = make_threshold_policy(cfg)


runs = [
    ("RF only", rf_only, dict(has_opt=False)),
    ("Optical only", optical_only, dict(has_rf=False, rf_assisted_acq=False)),
    ("Fixed-threshold hybrid", threshold, dict()),
]
all_results, sims = {}, {}
for scen, sp in [(k, v) for k, v in cfg["sim"]["scenarios"].items() if not k.startswith("_")]:
    env = Environment(cfg, event_scale=sp["event_scale"])
    horizon = env.t[-1] - 10.0
    results = []
    for name, pol, kw in runs:
        arr = make_traffic(cfg, env)
        sim = Simulator(cfg, env, pol, name=name, **kw)
        sim.count_generated(arr, horizon)
        print(f"[{scen}] running {name} ...", flush=True)
        results.append(sim.run(arr))
        sims[(scen, name)] = sim
    all_results[scen] = results

    hdr = f"{'':24s}{'thruput':>9s}{'TM lat':>9s}{'TM p99':>9s}{'TM miss':>9s}{'bulk lat':>10s}{'bulk miss':>10s}{'AoI':>8s}{'opt %':>7s}{'sw':>5s}{'fades':>6s}"
    print(f"\n=== scenario: {scen} (event_scale {sp['event_scale']}) ===\n" + hdr)
    print(" " * 24 + f"{'Mbps':>9s}{'s':>9s}{'s':>9s}{'%':>9s}{'s':>10s}{'%':>10s}{'s':>8s}")
    for r in results:
        print(f"{r['name']:24s}{r['throughput_Mbps']:9.1f}{r['tm']['latency_mean_s']:9.3f}{r['tm']['latency_p99_s']:9.3f}"
              f"{100*r['tm']['deadline_miss_rate']:9.1f}{r['bulk']['latency_mean_s']:10.2f}{100*r['bulk']['deadline_miss_rate']:10.1f}"
              f"{r['aoi_mean_s']:8.2f}{100*r['optical_share']:7.1f}{r['switches']:5d}{r['optical_fades']:6d}")
    print()

json.dump(all_results, open(os.path.join(RES, "step4_metrics.json"), "w"), indent=2)
results = all_results["stressed"]
env = Environment(cfg, event_scale=cfg["sim"]["scenarios"]["stressed"]["event_scale"])

# ---- plots ----
names = [r["name"] for r in results]
fig, ax = plt.subplots(1, 4, figsize=(15, 3.8))
fig.suptitle("Baselines, stressed scenario", fontsize=11)
vals = [
    ([r["throughput_Mbps"] for r in results], "Throughput (Mbps)", False),
    ([r["tm"]["latency_p99_s"] for r in results], "Telemetry latency p99 (s)", True),
    ([100 * r["tm"]["deadline_miss_rate"] for r in results], "Telemetry deadline misses (%)", False),
    ([r["aoi_mean_s"] for r in results], "Telemetry mean AoI (s)", True),
]
for a, (v, title, logy) in zip(ax, vals):
    a.bar(range(len(v)), v, color=["#888", "#d62728", "#1f77b4"])
    a.set_xticks(range(len(v))); a.set_xticklabels(["RF", "Optical", "Threshold"])
    a.set_title(title, fontsize=10); a.grid(alpha=0.3, axis="y")
    if logy:
        a.set_yscale("log")
fig.tight_layout(); fig.savefig(os.path.join(RES, "step4_comparison.png"), dpi=140)

s = sims[("stressed", "Fixed-threshold hybrid")]
fig, ax = plt.subplots(3, 1, figsize=(11, 7), sharex=True)
ax[0].plot(env.t, env.meas_margin, lw=0.4, label="measured optical margin")
ax[0].axhline(tp["down_db"], color="r", ls="--", lw=0.8, label="down threshold")
ax[0].axhline(tp["up_db"], color="g", ls="--", lw=0.8, label="up threshold")
ax[0].set_ylim(-10, 20); ax[0].set_ylabel("dB"); ax[0].legend(fontsize=7, loc="upper right")
ax[0].set_title("Fixed-threshold hybrid, stressed scenario: what the controller sees and does")
ax[1].plot(env.t, s.log_active, drawstyle="steps-post", lw=0.8)
ax[1].set_yticks([-1, 0, 1]); ax[1].set_yticklabels(["none", "RF", "optical"])
qmb = s.log_queue / 1e6
w = 50                                                    # show the 0.5 s running maximum (readable)
qmax = np.array([qmb[max(0, i - w):i + 1].max() for i in range(len(qmb))]) if len(qmb) < 2e5 else qmb
ax[2].plot(env.t, qmax, lw=0.8)
ax[2].set_ylabel("queue (MB)"); ax[2].set_xlabel("time (s)")
for a in ax:
    a.grid(alpha=0.3)
fig.tight_layout(); fig.savefig(os.path.join(RES, "step4_timeline.png"), dpi=140)
print("\nSaved results/step4_metrics.json, step4_comparison.png, step4_timeline.png")
