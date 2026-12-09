# Project overview, in plain words

**Project:** Latency-Aware Hybrid RF/Optical Satellite Terminal (design only)

## The big idea in one paragraph

Two satellites want to talk. A **laser (optical) link** is super fast, giving gigabits per second, but its beam is extremely narrow (about 0.03 milliradians). If the satellite shakes even a tiny bit, the beam misses and the link drops. A **radio (RF) link** is slow, giving kilobits per second, but it is wide and hardly ever drops. Our terminal carries **both** links and decides, moment by moment, which one to use so that data arrives **quickly** (low latency), not just in large amounts.

The radio also does a second job. It acts as a **"beacon" that tells the laser where to point**, so the laser can find the other satellite again much faster after it drops.

Everything we build feeds one shared file, `project_config.json`. Every step reads its numbers from that file and writes its results back into it, so all the steps stay consistent with each other.

---

## Step 1: The RF beacon antenna (HFSS)

**What:** We designed the small radio antenna that sends and receives the beacon at 2.25 GHz (S-band), and simulated it in Ansys HFSS.

| Substep | What we did | Why it matters |
|---|---|---|
| 1a. Pick the frequency and the link | We chose S-band at 2.25 GHz with 2 W, and checked that the signal is still strong enough at 5000 km. | X-band was too weak at long range with small antennas. S-band works. |
| 1b. Pick the board material | Rogers 5880, 3.175 mm thick. | A thicker board gives the antenna a wider bandwidth, so small manufacturing errors don't ruin it. |
| 1c. Linear patch (the "practice" antenna) | We built a simple square patch. HFSS showed its best frequency at 2.13 GHz instead of 2.25 GHz, so we shortened it to 41.61 mm. After that it tuned at 2.254 GHz, with 8.3 dBi gain and a 72° beam width. | This **calibrated** our formulas against HFSS, so the later designs started from correct numbers. |
| 1d. Circularly polarized (CP) patch | We cut two corners off the patch (L = 42.0 mm, cut = 4.4 mm) so it sends a "twisting" (RHCP) wave. Axial ratio was 3.7 dB. | Satellites rotate relative to each other. A twisting wave doesn't care about that rotation, while a flat (linear) wave could fade out. |
| 1e. 2×2 array for direction finding (AoA) | We placed four CP patches half a wavelength (66.6 mm) apart. By comparing the **phase difference** between the patches, the terminal can work out **which direction** the other satellite is in. Accuracy is about 0.32°. | This is what makes **RF-assisted acquisition** possible (novelty #4). The radio narrows down where to aim the laser. |
| 1f. HFSS limits | The full array went over the Student-licence mesh limit, so we ran a "lite" version and used the model's accuracy number. | It's good enough for a design-only project. A full far-field check is an optional extra for later. |

**Contribution:** We now have a real antenna size, gain and direction-finding accuracy. Later steps use these numbers: the RF fallback data rate in step 2, and the 3° → 1° search cone in steps 2 and 7.

---

## Step 2: Optical link budget (Python)

**What:** We worked out how much laser power actually arrives at the other satellite, and how fast we can send data.

| Substep | What we did | Why it matters |
|---|---|---|
| 2a. Beam size | 1550 nm laser, 1 W, 40 mm telescope. The beam half-width is 27.6 µrad. | The narrower the beam, the more power reaches the receiver, but the harder it is to point. |
| 2b. Received power and data rate | Received power is −34.7 dBm at 1000 km and −48.7 dBm at 5000 km. That gives 2.5 Gbps at 1000 km and 0.1 Gbps at 5000 km. | This gives the optical speed at each distance. |
| 2c. Pointing loss and fade probability | We used P_fade = exp(−θ_th² / 2σ²), the chance that shaking pushes the beam off target. | This is the key number linking **shaking (step 3)** to **dropouts (step 4)**. |
| 2d. RF fallback rate | The radio rate is 645 kbps at 1000 km and about 8 kbps at 5000 km. | This is how slow things get when we fall back to RF. |
| 2e. Acquisition time | Searching a 3° cone with no help takes about 6.7 s. With RF help (a 1° cone) it takes about 0.69 s, roughly **10× faster**. | This tells us how long an optical outage lasts after a drop. |

**Contribution:** Every "how fast" and "how long" number used by the simulator comes from here.

---

## Step 3: Pointing jitter model (Octave)

**What:** We simulated **how much the satellite shakes** and how well a fine-steering mirror cancels it.

| Substep | What we did | Why it matters |
|---|---|---|
| 3a. Sources of shaking | Slow attitude-control drift, solar panel wobble, reaction-wheel hum at about 50 Hz, random noise, and occasional sudden "events" (thruster firings, for example). | These are realistic causes of pointing error. |
| 3b. Fine-steering mirror loop | A 150 Hz control loop brings the error down from 22.8 µrad to about 1.6 µrad. | Without it the laser link would barely work. With it the link is stable most of the time. |
| 3c. Events | Sudden events briefly raise the error to about 11 µrad. | These are **the moments when the optical link fades**, which is exactly where smart switching pays off. |
| 3d. Outputs | `step3_jitter_20Hz.csv` gives the shaking level over time, plus the fade probability. | Step 4 replays this file as the "weather" the links experience. |

**Contribution:** This step gives the controller a realistic, time-varying risk of dropout instead of a made-up one.

---

## Step 4: Simulator plus baseline controllers (Python)

**What:** We built a small network simulator, a "virtual satellite day" lasting 600 s. It moves data packets over whichever link is active and measures how long each packet takes. We then tested three **simple** controllers to set the bar that our smart controller must beat.

| Substep | What we did | Why it matters |
|---|---|---|
| 4a. Environment | Distance slowly grows from 1500 to 4000 km. The laser speed and margin come from step 2, and the shaking comes from step 3. Every 10 ms we randomly decide whether the laser fades. | This joins steps 1 to 3 into one moving world. |
| 4b. Traffic | **Telemetry** is small and urgent: 1 kB every 0.1 s, with a deadline of 0.5 s. **Bulk** is big and patient: 1 MB files, with a deadline of 5 s. | Different data needs different treatment. That is the motivation for novelty #2. |
| 4c. Link events | A laser fade causes a re-acquisition wait (about 0.7 s with RF help, about 6.7 s without), and the interrupted packet is resent. | This is the real cost of a dropout. |
| 4d. Three baselines | **RF only**, **optical only**, and a **threshold switch**. The threshold switch moves to RF when the smoothed margin is below 1 dB, and back to optical when it is above 2.5 dB for 0.5 s. | These are the "before" numbers. |
| 4e. Metrics | Throughput, latency (mean and p99), deadline misses, Age of Information, time on optical, switches and fades. | These are the scores every later step is judged by. |

**Results (stressed scenario):** RF only is far too slow, so 100 % of telemetry misses its deadline. Optical only is fast, but each fade freezes everything: telemetry p99 is 8.6 s and 4.4 % of deadlines are missed. The threshold switch is much better (p99 70 ms, 0.5 % misses), but it only **reacts after** the margin has already dropped, and urgent telemetry still waits behind big bulk files.

**Contribution:** This shows exactly what the next steps must fix. Details are in `sim/README_step4.md`.

---

## Step 5: Latency-aware controller (Python)

**What:** A controller that picks the link that delivers each packet **soonest on average**, using E[delay] = queue + send time + P(loss) × (re-acquire + resend). Both links run at once: bulk goes on the laser, and each telemetry packet takes whichever link is quicker.

**Result (harsh test case):** Telemetry p99 drops from 490 ms (threshold) to 32 ms, deadline misses go from 1 % to 0, and link changes go from 10 to 2, with the same 200 Mbps. Most of the gain comes from keeping urgent data out from behind bulk files. The risk term P(loss) couldn't help yet, because vibration events give no warning, and that is what step 6 adds. Details are in `sim/README_step5.md`.

---

## Step 6: Predictive handover (Python)

**What:** We forecast the shaking over the next 0.5 s using two sources: a Kalman filter, and warnings from the spacecraft about planned thruster firings. Before a risky moment the controller briefly slows the laser, which buys margin, and moves urgent telemetry to the radio. That is "make-before-break".

**Result:** Laser dropouts fall from 5 to 2 in the harsh test case, from 3 to 1 in the stressed one and from 1 to 0 in the nominal one. That matches a controller that knows the future. The cost is slightly higher bulk tail latency, still far under its deadline. Details are in `sim/README_step6.md`.

---

## Step 7: RF-assisted optical acquisition (Python)

**What:** After a dropout, the laser has to search the sky in a spiral to find its partner again. The radio array from step 1 tells it the partner's direction to about 0.27°, compared with about 1° without it. That shrinks the search area about 13×. We simulated 200,000 searches to find the best search-cone size (2.5σ), then plugged the result into the full terminal.

**Result:** Acquisition is about 11× faster on average (4.8 s down to 0.44 s). Each laser outage shrinks from about 4 s to about 0.45 s, and bulk deadline misses go from 0.6 % to 0. An *uncalibrated* array barely helps, so the step 1 HFSS calibration is what makes this work. Details are in `sim/README_step7.md`.

---

## Step 8: Final comparison (Python)

`python sim/step8_comparison.py` takes about 1 minute. It writes `results/step8_metrics.json` and `results/step8_summary.png`. Every controller runs with the same physics and the same traffic.

**Harsh scenario (vibration ×3):**

| Controller | Telemetry p99 | Telemetry misses | Worst telemetry age | Bulk p99 | Laser dropouts |
|---|---|---|---|---|---|
| RF only | 590 s | 100 % | 590 s | 578 s | 0 |
| Optical only | 10.4 s | 8.7 % | 13.5 s | 10.2 s | 5 |
| Threshold (step 4) | 490 ms | 1.0 % | 1.96 s | 444 ms | 5 |
| + Latency-aware dual-link (step 5) | 32 ms | 0 % | 0.25 s | 84 ms | 5 |
| + Prediction (step 6) | 32 ms | 0 % | 0.28 s | 160 ms | 2 |
| **Final terminal (5 + 6 + 7)** | **32 ms** | **0 %** | **0.21 s** | **122 ms** | **2** |

Throughput is 200 Mbps for every controller except RF only (0.1 Mbps).

**Conclusions:**

1. Using both links beats using either one alone.
2. Latency-aware dual-link scheduling (step 5) gives the biggest single latency gain. Compared with the threshold switch, telemetry p99 is 15× lower and deadline misses are zero.
3. Prediction (step 6) removes 60 % of the laser dropouts. It costs a little bulk tail latency.
4. RF-assisted acquisition (step 7) makes each remaining outage about 9× shorter. It only works with the HFSS-calibrated array from step 1.

The optional extras (reinforcement learning, cross-link coding) were not built. The core project is complete.

---

## Optional extras: RL and cross-link coding (`sim/step9_extras.py`, about 2.5 min)

**A) RL controller.** A Q-learning agent learns the laser-rate choice that step 6 makes with a hand-written rule.

- It was trained on 30 randomly shifted and scaled copies of the jitter.
- Result: bulk p99 is lower (harsh 122 to 85 ms, stressed 96 to 78 ms). The trade-off is that it is a bit braver, with 3 dropouts instead of 2 in the harsh case.
- Telemetry is unchanged: 32 ms p99, 0 misses.
- Verdict: about as good as the hand rule, with a different trade-off. It doesn't clearly win.

**B) Cross-link coding.** Every telemetry packet is sent on both links, and the first copy to arrive counts.

- Result: no improvement at all (identical latency, misses and age), because the step 5 router already moves telemetry to the radio whenever the laser is risky or down.
- Coding bulk data across the links is pointless here. The radio is about 1000× slower than the laser, so radio parity could protect less than 0.2 % of the bulk stream.

**Overall:** the four core ideas (steps 5 to 7) give essentially all of the gain. The extras confirm that the design is already near the limit for this scenario.

---

## What comes next and why

| Step | Idea in simple words | Fixes this problem from step 4 |
|---|---|---|
| 5. Latency-aware controller (done) | Pick the link with the smallest **expected delay**: E[delay] = queue wait + send time + P(loss) × (re-acquire + resend). Give telemetry and bulk separate queues, and send telemetry over RF while bulk uses the laser. | Thresholds ignore the queue and the cost of a drop. Urgent data gets stuck behind bulk. |
| 6. Predictive handover (done) | Forecast the fade (Kalman filter or LSTM) and switch **before** it happens ("make-before-break"). | The threshold controller only reacts after the fact. |
| 7. RF-assisted acquisition (done) | Use the AoA from step 1 to shrink the search cone from 3° to 1°, so the laser comes back about 10× faster. | Long outages after each fade. |
| 8. Comparisons (done) | Put every controller side by side, in both scenarios. | This proves each novelty with numbers. |
| (Optional) RL, cross-link coding | A learned controller, and error-correcting codes across the two links. | These are extras for further gains. |
