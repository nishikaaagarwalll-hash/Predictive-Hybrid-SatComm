# Step 6: Predictive handover (make-before-break)

## The idea in plain words

Step 5 found a problem. Its "chance of dropout" term never helped, because it only looked at the shaking *right now*, and a vibration event knocks the laser out within about 10 ms. You can't dodge a punch you only notice after it lands.

Step 6 **predicts** the shaking over the next 0.5 s and acts **before** the dropout. This is called "make-before-break": set up the safe option first, then take the risk.

**Two ways to see it coming:**
1. **Kalman filter.** A small filter tracks how strong the shaking is. It knows from step 3 that an event dies away over about 0.3 s. As soon as an event starts, it can say "this will stay rough for the next few hundred ms". It sees the jitter one 10 ms step late, like a real sensor would.
2. **Warnings from the spacecraft (bus schedule).** Thruster firings and momentum dumps are *commanded*, so the spacecraft knows they are coming. Here 75 % of events are announced 2 s early, with ±0.2 s timing error. The other 25 % are surprises.

**Two things it does with the forecast:**
1. **Slow the laser down for a moment.** A lower data rate needs less received power, so the link can survive a bigger pointing error. Going from 2.5 to 0.1 Gbps buys about 14 dB of margin. The controller picks the fastest rate that keeps the chance of a dropout in the next 0.5 s below 0.1 %.
2. **Move urgent telemetry to the radio first.** This uses the step 5 E[delay] router, but fed with the *forecast* shaking, so nothing urgent is on the laser when it shakes.

## What was compared (same physics and traffic as steps 4 and 5)

| Controller | Notes |
|---|---|
| Threshold | Step 4 baseline |
| Latency-aware dual-link | Step 5 |
| Predictive, Kalman only | Step 6 without spacecraft warnings |
| **Predictive, Kalman + bus schedule** | **Full step 6** |
| Oracle | Knows the true future shaking. An upper bound on what any predictor (Kalman, LSTM, anything) could achieve. |

## Results

| Laser dropouts in 600 s | Nominal | Stressed | Harsh |
|---|---|---|---|
| Threshold (step 4) | 1 | 3 | 5 |
| Latency-aware (step 5) | 1 | 3 | 5 |
| Predictive, Kalman only | 0 | 1 | 3 |
| **Predictive, Kalman + bus** | **0** | **1** | **2** |
| Oracle (perfect forecast) | 0 | 1 | 2 |

Other measures in the harsh scenario:

- Telemetry p99 stays at 32 ms with 0 % missed deadlines. Step 5 had already reached this floor.
- Throughput stays at 200 Mbps.
- The bulk p99 latency rises from 84 ms to 160 ms. This is the price of slowing the laser for a moment, and it is still far below the 5 s deadline.

## What we learned (honest version)

1. **Prediction removes 60 to 100 % of the laser dropouts.** Every dropout avoided saves a re-acquisition and a resend.
2. **The Kalman filter does most of the work.** Many dropouts happen during the 0.3 s ring-down after the first hit, and the filter sees that coming.
3. **Spacecraft warnings catch the first hit of commanded events.** With them, step 6 matches the *oracle*, so a fancier predictor such as an LSTM cannot do better on these dropouts. The 2 that remain are events so strong that even the slowest laser rate can't survive them. The radio covers those.
4. **Why not an LSTM?** The surprise events in our model arrive at random (Poisson), so there is no pattern to learn ahead of time. The oracle result shows that the Kalman filter plus warnings already reaches the best possible dropout count. An LSTM would only make sense with real flight data that contains precursors.
5. **The trade-off:** slowing down early costs a little bulk latency (tens to about 100 ms) in exchange for fewer dropouts.

## Run it (Windows PowerShell)

```powershell
cd "hybrid_terminal (1)\hybrid_terminal"
python sim\step6_predictive.py
```

It takes about 20 s. It writes three files to `results\`:

- `step6_metrics.json`
- `step6_comparison.png`
- `step6_timeline.png`, which shows one event: the warning arrives, the laser slows, the event hits, there is no dropout, and the laser goes back to full speed.

## Code

- **`sim/step6_predictive.py`**
  - `PredictiveSimulator`: the step 5 dual-link controller plus `forecast()` (Kalman filter, bus warnings or oracle) and `choose_opt_rate()` (rate back-off).
- **`sim/common.py`**
  - The dual-link simulator can now choose the laser rate itself, so a dropout uses the margin of the rate actually in use.
  - The `risk_sigma()` hook lets later controllers supply their own forecast.
- **Settings:** `project_config.json`, section `sim.predictive_policy`.
