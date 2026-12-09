# Step 5: Latency-aware controller (novelties 1 and 2)

## The idea in plain words

The step 4 threshold switch only asks one question: *"Is the laser signal above X dB?"* It ignores two things that matter for how quickly data actually arrives:

- **What is waiting in the queue.** A tiny urgent telemetry packet stuck behind a 1 MB bulk file waits a long time on a slow link.
- **What a dropout costs.** If the laser drops, the data is lost. It has to wait for re-acquisition (about 0.7 s) and then be sent again.

The step 5 controller asks a better question instead: **"Which link gets this packet there soonest, on average?"**

```
E[delay] = queue wait + transmission time + propagation
           + P(loss) x (re-acquisition time + retransmission timeout)
```

- **Queue wait and transmission time** are the bytes ahead of the packet plus its own size, divided by the link rate (from step 2).
- **Propagation** is the distance divided by the speed of light.
- **P(loss)** is the chance the laser drops while the packet is in flight. It uses the step 2 formula `p = exp(-θth²/2σ²)` per 10 ms, with σ coming from the fine-pointing sensor (the step 3 model).
- **Re-acquisition** uses the step 2 RF-assisted acquisition time. If the laser is already down, the controller instead uses the expected remaining scan time.

**Traffic classes (novelty 2).** The radio and the laser are separate pieces of hardware, so both can send at the same time:

- **Bulk** files always go on the laser. The radio is far too slow for them: 1 MB over RF would take about 30 s.
- **Each telemetry packet** goes on whichever link has the lower E[delay]. This choice is re-checked every 10 ms for packets that have not started sending yet.

## What was compared

All controllers see the same physics and the same traffic as in step 4.

| # | Controller | What it adds |
|---|---|---|
| 1 to 3 | RF only, optical only, threshold | The step 4 baselines. They use one shared queue (FIFO). |
| 4 | Threshold + priority | Telemetry jumps ahead of bulk. This isolates how much the queue order alone helps. |
| 5 | Latency-aware switch | Uses one link at a time, picking the link with the lowest E[delay]/deadline summed over both classes. |
| 6 | **Latency-aware dual-link** | **The step 5 design.** Both links run at once, and each telemetry packet goes on the link with the lowest E[delay]. |
| 7 | Dual-link without risk term | An ablation test: P(loss) is set to 0. |

There are three test cases: **nominal**, **stressed** (vibration events ×2) and **harsh** (×3, new in step 5).

## Results

| Harsh scenario | Telemetry p99 | Telemetry deadline misses | Worst telemetry age | Bulk mean latency | Link changes |
|---|---|---|---|---|---|
| Optical only | 10.4 s | 8.7 % | 13.5 s | 495 ms | 0 |
| Threshold (step 4) | 490 ms | 1.0 % | 1.96 s | 43 ms | 10 |
| Threshold + priority | 67 ms | 0 % | 0.30 s | 43 ms | 10 |
| Latency-aware switch | 33 ms | 0 % | 0.28 s | 37 ms | 10 |
| **Latency-aware dual-link** | **32 ms** | **0 %** | **0.25 s** | **36 ms** | **2** |

In the stressed scenario, the threshold switch gets a p99 of 70 ms with 0.5 % misses. The dual-link controller gets a p99 of 32 ms with 0 % misses. All controllers keep the same throughput, 200 Mbps.

## What we learned (honest version)

1. **Separating the traffic classes is the biggest single win.** The threshold switch's misses come from telemetry stuck behind bulk files on the slow radio during a dropout (see `step5_timeline.png`). Giving telemetry priority alone removes them.
2. **E[delay] fixes what is left.** It cuts the p99 by about half again compared with threshold + priority. It also comes back to the laser as soon as the laser is usable, with no fixed 0.5 s wait like the threshold switch has.
3. **Dual-link removes almost all switching.** Only telemetry moves between links (2 moves instead of 10 link switches), so bulk is never interrupted by the switching delay. It also gives the best worst-case age of information.
4. **The risk term P(loss) made no difference here.** In our jitter model, a vibration event hits within one 10 ms sample, so there is no warning time to act on. "React faster" cannot beat "no warning". That is exactly why **step 6 (predictive handover)** forecasts σ ahead of time: the P(loss) term only helps once it has a forecast to work with.

## Run it (Windows PowerShell)

```powershell
cd "hybrid_terminal (1)\hybrid_terminal"
python sim\step5_latency_aware.py
```

It takes about 1 minute. It writes `results\step5_metrics.json`, `results\step5_comparison.png` and `results\step5_timeline.png`.

## Code

- `sim/common.py` gains two things:
  - `expected_delay()`, the formula above.
  - `DualLinkSimulator`, which runs both links at once with per-class queues.
- The step 4 threshold policy now lives in `common.py` as `make_threshold_policy()`, so every step compares against exactly the same baseline.
- Settings are in `project_config.json` under `sim.latency_policy`. The new `harsh` scenario is in `sim.scenarios`.
