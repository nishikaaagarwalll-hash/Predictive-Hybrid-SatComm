# Step 3: Pointing jitter and vibration model (GNU Octave)

Run it from the project folder with `octave --no-gui octave/jitter_model.m`, or in the Octave GUI: `cd` to the project folder, then type `run octave/jitter_model.m`. It runs in about 2 seconds and needs no extra packages (tested on Octave 8.4). All inputs are in `project_config.json → jitter`, and it reads the beam and margins from `optical.derived` (step 2).

## 1. What shakes the laser beam (per axis, x and y independent)
| Source | Model | Size |
|---|---|---|
| Attitude-control residual | low-pass noise, 0.5 Hz corner | 20 µrad rms |
| Solar-array bending mode | lightly damped resonance, 0.8 Hz | 10 µrad rms |
| Reaction-wheel imbalance | lines at 50 Hz and 100 Hz, wheel speed wandering ±8 Hz | 3 and 1.5 µrad rms |
| Electronics / cryocooler | white noise | 1 µrad rms |
| **Transient events** (thruster firing, momentum dump, mechanism shock) | decaying 60 Hz panel ringing (0.3 s), random times (mean every 45 s), size 30–200 µrad | 8 events in 10 min |

Without any fine pointing, the line of sight wanders by **≈ 22.7 µrad rms**. That is almost the whole 27.6 µrad beam half-width from step 2, so a fine-pointing loop is essential.

## 2. Fine pointing: fast steering mirror + quad-cell tracking sensor
The loop is modelled as a type-2 loop. Its error rejection is S(s) = s²/(s² + 2ζω_c s + ω_c²), with ζ = 0.7, and the sensor noise equivalent angle is 0.5 µrad. The residual error is S·disturbance + (1−S)·sensor noise.

| Loop bandwidth | 10 Hz | 20 | 50 | 100 | **150** | 200 | 300 | 500 |
|---|---|---|---|---|---|---|---|---|
| Residual jitter (µrad rms per axis) | 5.4 | 4.6 | 3.4 | 2.1 | **1.6** | 1.3 | 1.2 | 1.0 |

The design uses **150 Hz**. Above that the gain flattens, because the sensor noise and the high-frequency lines start to dominate (`step3_sigma_vs_bandwidth.png`, `step3_psd.png`).

## 3. Result: what the optical link sees
- **Quiet time:** σ ≈ **1.55 µrad** per axis, and the mean radial error is about 2 µrad. Step 2 showed that the fade probability is negligible at this level.
- **During events:** σ(t) jumps to **5–11 µrad** for a few hundred ms, which shows up as spikes in `step3_sigma_timeseries.png`. During those spikes P_fade reaches 10⁻³ to 10⁻¹ at 10 Gbps / 1 000 km (2.5 dB margin). These short, sudden fades are what the predictive handover (step 6) must anticipate.
- **Fraction of time with P_fade > 10⁻³:** 0.18 % at 10 Gbps / 1 000 km and 0.05 % at 2.5 Gbps / 1 000 km.
- **Rayleigh check:** the simulated radial-error histogram matches the Rayleigh model that step 2 assumed (`step3_rayleigh_check.png`), so the P_fade formula is justified.

## 4. Files for the next steps
| File | Content | Used by |
|---|---|---|
| `results/step3_jitter_20Hz.csv` | t, σx, σy, σ, radial rms, event flag, P_fade for 3 link cases, every 50 ms over 10 min | step 4 (threshold switch) and step 5 (latency-aware controller) |
| `results/step3_jitter_highrate_10s.csv` | raw ex, ey at 2 kHz around the first event | step 6 (Kalman / LSTM predictor) |
| `results/step3_summary.json` | key numbers | write-up |

## 5. Things you can change
- `jitter.events`: make events larger or more frequent to stress-test the controller (this is the main knob for the comparison study).
- `jitter.fine_pointing.bandwidth_hz`: a cheaper, slower terminal (for example 50 Hz) gives a 3.4 µrad baseline jitter.
- `jitter.seed`: gives a different random realisation. Use several seeds for Monte-Carlo statistics.
