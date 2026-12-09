# Step 4: Baseline controllers (the "before" picture)

Run it from the project folder with `python sim\step4_baselines.py`. It takes about 1 minute (2 scenarios × 3 controllers). Settings are in `project_config.json → sim`.

## What is simulated
This is a 10-minute pass with time steps of 10 ms. The range grows from 1 500 km to 4 000 km, so the laser's data rate steps down from 2.5 to 1 to 0.5 Gbps.
- **Physics, the same for every controller.** The optical margin vs range comes from step 2. The pointing jitter σ(t) comes from step 3, with a random pointing error drawn every 10 ms. If the error eats the whole margin, the laser link is **lost**. It then has to re-acquire: up to 1.4 s with RF help (step 1) or up to 13.5 s without. RF always works but is slow (≈ 100–400 kbps).
- **Traffic:** telemetry is 1 kB every 0.1 s, with a 0.5 s deadline. Bulk payload is 200 Mbps on average in 1 MB chunks, with a 5 s deadline. Everything shares **one queue** (first in, first out).
- **Two scenarios:** *nominal* uses the step-3 vibration as it is. *Stressed* makes the vibration events twice as strong.

## The three baselines
| Controller | Rule |
|---|---|
| RF only | always RF |
| Optical only | always laser, with no RF beacon, so re-acquisition is cold |
| Fixed-threshold hybrid | uses the laser while the smoothed measured margin is > 1 dB. Below that (3 samples in a row) or when the link is lost, it moves to RF. It returns when the margin is > 2.5 dB for 0.5 s |

## Results (stressed scenario)
| | Throughput | Telemetry latency mean / p99 | Telemetry deadline misses | Mean AoI | Time on laser | Switches | Laser fades |
|---|---|---|---|---|---|---|---|
| RF only | 0.1 Mbps | 255 s / 590 s | 100 % | 295 s | 0 % | 0 | 0 |
| Optical only | 200 Mbps | 0.25 s / **8.6 s** | **4.4 %** | 0.30 s | 96.3 % | 0 | 3 |
| Fixed-threshold hybrid | 200 Mbps | 0.03 s / 0.07 s | 0.5 % | 0.08 s | 99.4 % | 6 | 3 |

(In the nominal scenario, the optical-only and threshold controllers both stay below 1 % telemetry misses; there was only one fade.)

## What this tells us
1. **RF alone cannot carry the mission.** It is about 2 000× too slow for the payload, so the queue grows without limit.
2. **Laser alone is fast but fragile.** Each fade means a blind re-acquisition of up to 13.5 s. During that time telemetry piles up behind payload data, which produces the 8.6 s p99 latency and the 4.4 % missed deadlines.
3. **The fixed-threshold hybrid is much better**, mostly because the RF beacon makes re-acquisition about 10× faster (steps 1 + 2). But it is purely *reactive*. It switches only after the margin has already dropped, so it still loses the laser link 3 times, and every switch costs a 50 ms gap.

These are the numbers to beat. The next steps attack exactly the remaining weaknesses:
- **Step 5, latency-aware selection:** pick the link with the lowest *expected delay*, using P_fade from σ(t).
- **Traffic-class scheduling:** telemetry should never wait behind payload, and could even ride on RF all the time.
- **Step 6, predictive handover:** forecast σ(t) a few hundred ms ahead and move traffic *before* the fade.

## Files
`results/step4_metrics.json` (all numbers, both scenarios), `results/step4_comparison.png`, `results/step4_timeline.png`. The shared simulator in `sim/common.py` is reused by every later step.
