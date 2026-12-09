# Step 2: Optical link budget (1550 nm LEO–LEO crosslink)

Run: `python optical/optical_link_budget.py` (numpy and matplotlib only). Inputs are in `project_config.json → optical`, `rf_fallback`. Outputs go to `results/step2_summary.json`, the `results/step2_*.png` plots, and `optical.derived` / `rf_fallback.derived` in the config.

## 1. Terminal assumptions (small/medium LEO laser terminal class)
| Item | Value | Why |
|---|---|---|
| Wavelength | 1550 nm | Telecom parts (EDFA, InGaAs), eye-safe, standard for ISLs |
| Tx power | 1 W (30 dBm) | EDFA booster typical of small terminals |
| Tx/Rx aperture | 40 mm | fits a small-sat optical head |
| Beam | truncated Gaussian, aperture/waist = 1.12 | maximises on-axis gain |
| Losses | Tx optics 1 dB, Rx optics 1.5 dB, coupling/tracking split 2 dB | typical budget values |
| Receiver | EDFA-preamplified OOK, 150 photons/bit at BER 1e-9 | practical (theory ≈ 40 ppb) |
| Static pointing bias | 2 µrad | residual after fine pointing |
| Required margin | 3 dB | |

## 2. Results
- **Beam:** w0 = 17.9 mm, half-angle divergence θ0 = **27.6 µrad** (55 µrad full). Tx gain 100.2 dBi, Rx gain 98.2 dBi.
- **Received power:** −34.7 dBm at 1 000 km and −48.7 dBm at 5 000 km.

| Rate | Margin at 1 000 km | Margin at 5 000 km |
|---|---|---|
| 10 Gbps | 2.5 dB (just short) | −11.5 dB |
| 2.5 Gbps | **8.5 dB** | −5.5 dB |
| 1 Gbps | 12.5 dB | −1.5 dB |
| 0.5 Gbps | 15.5 dB | **1.5 dB** |
| 0.1 Gbps | 22.5 dB | **8.5 dB** |

The optical link is therefore **rate-adaptive**: 2.5 Gbps up to about 1 900 km, 1 Gbps up to about 3 000 km, 0.5 Gbps up to about 4 200 km, and 100 Mbps at 5 000 km (`step2_rates.png`). The blue curve in that plot is a continuous rate-versus-range model, which the latency simulator should use.

## 3. Pointing: the key input for the controller
- Pointing loss: **L_p(θe) = exp(−2θe²/θ0²)**. 1 dB of loss comes at 9.4 µrad of error, and 3 dB at **16.2 µrad**.
- If the jitter is Gaussian on each axis (σ per axis), the radial error is Rayleigh-distributed. The link fades once the pointing loss uses up the whole margin M:

  **P_fade(σ, M) = exp(−θth² / (2σ²)),  θth = θ0·√(M·ln10/20)**

  This is the *P(link loss)* term in the latency-aware controller's E[delay]. It is very small at σ ≈ 1–2 µrad but rises steeply. For example, at 2.5 Gbps and 1 000 km (8.5 dB margin), P_fade = 7·10⁻¹¹ at σ = 4 µrad and 3·10⁻⁵ at σ = 6 µrad. The jitter model (step 3, Octave) will supply σ(t), and the predictor (step 6) will forecast it.

## 4. RF fallback (reuses the step 1 antennas)
The fallback runs at S-band with 2 W, an 8.3 dBi patch (HFSS result), a summed 2×2 receive array (+6 dB) and BPSK with rate-1/2 LDPC (Eb/N0 2.5 dB + 2 dB implementation + 3 dB margin):

| | 1 000 km boresight | 5 000 km boresight | 5 000 km, 30° off-axis |
|---|---|---|---|
| Rate | **≈ 645 kbps** | ≈ 26 kbps | **≈ 8 kbps** |

RF is 3 to 4 orders of magnitude slower than optical but always available. It is a good fit for telemetry and commands (novelty 2), and it shows why a re-acquisition penalty can still make RF the faster choice for small urgent packets (novelty 1).

## 5. RF-assisted acquisition (ties step 1 to step 2)
Acquisition uses a separate wide beacon laser: 1 W, 1 mrad full divergence, 10 pW detector threshold. That gives **8.6 dB margin at 5 000 km**. The spiral scan uses 0.8 overlap and 1 ms dwell per spot.

| | Cone (3σ) | Spots | Full scan | Mean time to acquire |
|---|---|---|---|---|
| Cold start (no RF) | 3.0° | 13 458 | 13.5 s | **6.7 s** |
| RF AoA assisted (σ = 0.32°) | 0.96° | 1 378 | 1.4 s | **0.69 s** |

That is a **≈ 9.8× faster** acquisition. The re-acquisition time feeds E[delay] directly: about 0.7 s with RF assist versus about 6.7 s without.

## 6. Assumptions to revisit
- No background light. Sun-in-field-of-view outages can be added later as an extra fade source.
- On-off keying (OOK) with a fixed photons-per-bit figure. Coherent or PPM receivers would need about 5 to 10 dB less power.
- Point-ahead angle and Doppler are not in the power budget (the terminal hardware handles them).
- Ranges are fixed at 1 000–5 000 km. Skyfield orbit profiles will replace this with a range-versus-time curve in the simulation step.
