# Step 7: RF-assisted optical acquisition (novelty 4)

## The idea in plain words

The communication laser beam is incredibly narrow, about 0.03 mrad. After a dropout, or at power-up, the terminal only knows roughly where its partner is, to within a few degrees. So it sweeps a wider "searchlight" laser (1 mrad) in a **spiral**, starting from its best guess and moving outward, until the partner sees it. Then it locks on.

**The smaller the patch of sky you have to search, the faster you find the partner.**

The radio beacon from step 1 helps here. Its 2×2 array measures **which direction the radio signal comes from** (angle of arrival, AoA) to about 0.3°. Without it, the terminal only knows the direction to about 1° (per axis), from coarse attitude sensors and orbit predictions. Searching a patch about 3.7× narrower in each direction means about 13× less area to search.

## What this step does

| Part | What it does | Why |
|---|---|---|
| A. AoA accuracy vs range | Uses the step 1 error model. The noise part grows with distance, and the phase-calibration part (from the HFSS phase table) stays fixed. | Shows the RF clue is good at every range in the mission. |
| B. Spiral-scan Monte Carlo | Runs 200,000 simulated searches. The partner's true direction scatters around the best guess (Gaussian). The spiral starts at the centre, and each pass has a 90 % chance of being detected. If the partner is missed, the search restarts with a 1.5× bigger cone. A 0.1 s lock-on time is added. | This is more realistic than step 2's "uniform in a disc" estimate. It also tells us the **best search-cone size**. |
| C. Whole-terminal test | The acquisition model is plugged into the step 6 controller, and each case is averaged over 10 runs. | Shows what faster re-acquisition means for real data. |

There are three cases:

- **Cold:** no RF help, coarse knowledge only.
- **RF-assisted, uncalibrated AoA:** phases are off by 8°.
- **RF-assisted, calibrated AoA:** this is the step 7 design.

The terminal always **combines** the AoA with its coarse knowledge, so a bad AoA can never make things worse.

## Results

**Acquisition time (at 2750 km):**

| Case | Direction error | Mean | Median | 99 % of searches done within |
|---|---|---|---|---|
| Cold (no RF) | 1.00° | 4.8 s | 2.5 s | 33 s |
| RF, uncalibrated AoA | 0.90° | 3.9 s | 2.1 s | 27 s |
| **RF, calibrated AoA** | **0.27°** | **0.44 s** | **0.28 s** | **2.5 s** |

- RF assistance makes acquisition **about 11× faster** on average.
- The best search cone is **2.5σ** in every case. A smaller cone misses the partner too often. A bigger cone wastes time searching empty sky after a missed detection.
- The step 2 estimate (0.69 s) was roughly right on the average, but it missed the long tail. Repeated passes sometimes push a search to 2 to 3 s.

**Whole terminal, harsh scenario (step 6 controller, mean of 10 runs):**

| Case | Laser outage per dropout | Worst bulk-file delay | Bulk deadline misses | Telemetry worst age |
|---|---|---|---|---|
| Cold (no RF) | 4.2 s | 7.0 s (over the 5 s deadline) | 0.63 % | 1.7 s |
| RF, uncalibrated AoA | 3.4 s | 5.7 s | 0.42 % | 1.4 s |
| **RF, calibrated AoA** | **0.45 s** | **1.1 s** | **0 %** | **0.33 s** |

## What we learned (honest version)

1. **RF assistance cuts each laser outage about 9×**, from about 4 s to about 0.45 s. It removes all bulk deadline misses, because no outage lasts longer than the 5 s deadline anymore.
2. **Calibration is essential.** An uncalibrated array (8° phase errors) is barely better than no RF at all. The HFSS embedded-element phase table from step 1 is what makes the AoA useful. That is why step 1 mattered.
3. **Range barely matters.** The AoA error is set mostly by the calibration residual, not by noise, so it only grows from 0.26° to 0.32° between 1000 and 5000 km.
4. **Telemetry is mostly protected anyway.** Steps 5 and 6 already send telemetry over the radio during an outage. Faster re-acquisition mainly helps **bulk data** and the time the terminal spends without its fast link.
5. **Steps 4 to 6 were already using a good guess.** They used the step 2 estimate for RF-assisted acquisition, and the step 7 model gives almost the same system results (0.45 vs 0.48 s per dropout). So the earlier conclusions still hold.

## Run it (Windows PowerShell)

```powershell
cd "hybrid_terminal (1)\hybrid_terminal"
python sim\step7_rf_assisted_acq.py
```

It takes about 4 minutes, because it runs 10 repeats of every case. It writes three files to `results\`:

- `step7_metrics.json`
- `step7_acquisition.png`
- `step7_system.png`

To make it faster, lower `system_repeats` in `project_config.json` (section `acquisition_model`).

## Code

- `sim/step7_rf_assisted_acq.py`
  - `aoa_sigma_deg()`: AoA error vs range.
  - `acq_times()`: the spiral-scan Monte Carlo.
  - `best_k()`: the search-cone sweep.
  - Plugs into the step 6 `PredictiveSimulator`.
- `sim/common.py`: the simulators now have a `reacq_time()` hook (`reacq_sampler`), so any acquisition model can be plugged in.
- `sim/step6_predictive.py`: now importable (it only runs when started directly).
- `project_config.json`: settings and results are in `acquisition_model`, including `derived`.
