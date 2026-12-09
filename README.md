# Latency-Aware Hybrid RF/Optical Satellite Terminal (design + simulation)

An inter-satellite terminal that carries a fast **1550 nm laser link** and a robust **S-band RF link**. It decides every 10 ms which link each packet should use, so that data arrives *soon*, not just in bulk. The RF side has two jobs: it is the fallback link, and it is a 2×2 angle-of-arrival array that points the laser.

**Novelties:**
1. Latency-aware switching on E[delay] = queue + transmission + P(loss)·(re-acquisition + resend).
2. Traffic-class dual-link scheduling.
3. Predictive make-before-break handover (Kalman filter + spacecraft event schedule).
4. RF-assisted optical acquisition.
5. Extras: an RL controller and cross-link coding.

**Plain-language walkthrough of every step and every result:** [PROJECT_OVERVIEW.md](PROJECT_OVERVIEW.md)

## Repository map

| Step | What | Files |
|---|---|---|
| 1 | HFSS beacon antenna: linear patch, RHCP patch, 2×2 AoA array | `design/beacon_design.py`, `hfss/build_beacon_hfss.py`, `hfss/aedt/` (AEDT projects), `results/hfss_screenshots/` (HFSS results) |
| 2 | Optical link budget | `optical/optical_link_budget.py` |
| 3 | Pointing jitter + fine-steering loop (Octave) | `octave/jitter_model.m` |
| 4 to 9 | Network simulator and controllers | `sim/common.py`, `sim/step4_baselines.py` … `sim/step9_extras.py` |
| All | Single source of truth for every number | `project_config.json` |

## HFSS results (Ansys AEDT Student 2025 R2)

| Model | Result | Files in `results/hfss_screenshots/` |
|---|---|---|
| Linear patch (L = 41.61 mm) | S11 dip at 2.254 GHz / −45.6 dB, 8.3 dBi gain, 72° HPBW | `linear_s11`, `linear_gain_cuts`, `linear_zin`, `linear_z_params` |
| RHCP truncated-corner patch, trial 1 (L = 44.31 mm) | Two dips (2.12 and 2.205 GHz): too long | `cp_trial1_*` |
| RHCP patch, final (L = 42.0 mm, cut = 4.4 mm) | S11 −12.5 dB at 2.25 GHz, axial ratio 3.7 dB at boresight | `cp_final_s11`, `cp_final_axial_ratio`, `cp_s11_trial1_vs_final` |
| 2×2 AoA array (λ/2 = 66.6 mm, student-mesh "lite" run) | Coupling < −17 dB, all four elements matched | `array_s_params`, `array_zin`, `array_gain_cuts` |

## Run

```
pip install -r requirements.txt
python design/beacon_design.py          # step 1 design numbers
python optical/optical_link_budget.py   # step 2
octave octave/jitter_model.m            # step 3 (results already included)
python sim/step8_comparison.py          # final comparison of every controller (about 1 min)
```

HFSS models are rebuilt with `python hfss/build_beacon_hfss.py --model linear|cp|array --solve --export`. This needs Ansys AEDT and PyAEDT.

---

# Step 1: RF beacon antenna and 2×2 AoA array (HFSS)

Part of *Design and Simulation of a Latency-Aware, Predictive Hybrid RF/Optical Communication Terminal for Satellite Links*.

The RF side has two jobs in this project. It is the **beacon/fallback link**, and it is the **angle-of-arrival (AoA) sensor** that shrinks the optical search cone (novelty 4). Every antenna number below is derived from those two jobs, and every input lives in `project_config.json` so later steps reuse it.

```
hfss_beacon/
├── project_config.json          single source of truth (inputs + derived antenna dimensions)
├── design/beacon_design.py      system derivation + patch design + numerical checks (run first)
├── design/aoa_from_hfss.py      AoA calibration/accuracy from HFSS far fields (--demo works without HFSS)
├── hfss/build_beacon_hfss.py    PyAEDT script: builds, solves, exports the 3 HFSS models
└── results/                     design_summary.json, plots, HFSS exports land in results/hfss/
```

---

## 1. From system requirements to antenna specs

### 1.1 Geometry
LEO–LEO crosslink, range **1 000–5 000 km**, worst-case relative speed **15 km/s** (head-on). That gives a Doppler of **±113 kHz** at 2.25 GHz, which the receiver handles in its frequency search. The antenna bandwidth does not need to cover it, because 113 kHz is tiny next to a patch's ~60 MHz.

### 1.2 Band choice: S-band 2.25 GHz (2200–2290 MHz)
Two facts decide it:

1. **AoA accuracy does not depend on frequency.** For an interferometer, σθ = σΔφ / (k·d·cosθ). With d = λ/2 we get k·d = π, so accuracy depends only on the phase error (SNR and calibration), not on the band.
2. **The link budget does depend on it.** Low-gain, wide-beam antennas are needed at both ends to cover the acquisition field of view. With the same antenna gain, free-space loss is 20·log(8.2/2.25) ≈ **11 dB worse at X-band**.

| Case (2 W, 6 dBi patches, Tsys 460 K) | C/N0 S-band | C/N0 X-band | Required |
|---|---|---|---|
| 1 000 km, boresight | 55.0 dB-Hz | 43.7 dB-Hz | 30 dB-Hz |
| 5 000 km, boresight | 41.0 dB-Hz | 29.8 dB-Hz | 30 dB-Hz |
| 5 000 km, both at ±30° FOV edge | **37.9 dB-Hz (+7.9 dB margin)** | **26.7 dB-Hz (−3.3 dB, fails)** | 30 dB-Hz |

The cost of S-band is size: λ/2 = 66.6 mm, so the 2×2 array is about 15 × 15 cm. That fits a small-satellite face.

### 1.3 Polarisation: RHCP
The two satellites can have any relative roll. With linear polarisation, the beacon could fade to zero. With circular polarisation, the loss stays at about 0.5 dB if the axial ratio is below 3 dB. Roll adds the same phase to all four elements, so it **cancels in the phase differences** that AoA uses.

### 1.4 AoA requirement, set by the optical search cone
- Cold-start pointing uncertainty (coarse attitude + TLE ephemeris): **3° (3σ)**, a config input you can sweep later.
- Target after RF assistance: **≤ 1° (3σ)**, so **σθ ≤ 0.33°**.
- Over a ±30° field of view, with two baselines per axis averaged, each element pair needs **σΔφ ≤ 1.3°**.
- Budget: receiver noise at the worst case (5 000 km, FOV edge, 1 ms coherent × 1 000 snapshots = 1 s) gives **0.73°**. The phase calibration residual after the HFSS table is **1.0°** (input).
- Predicted result: **σθ ≈ 0.32° worst case** (Monte-Carlo: 0.25° at boresight, 0.32° at 30°). This **meets** the target.
- Without calibration (a typical 8° phase error), σθ ≈ 2.1°. That is barely better than the cold-start cone, which is why the HFSS phase table matters.

Payoff (provisional optical numbers, replaced in step 2): spiral-scan time scales with (cone/beam)², so 3° → 0.96° gives a **≈ 9.7× faster acquisition**.

### 1.5 Resulting antenna requirements

| Parameter | Requirement | Where it comes from |
|---|---|---|
| Centre frequency | 2.25 GHz | §1.2 |
| S11 < −10 dB bandwidth | ≥ 40 MHz (1.8 %) | ±0.02 εr tolerance shifts f0 by ~10 MHz; ×4 margin |
| Axial ratio < 3 dB | ≥ 20 MHz around f0 | same tolerance |
| Element gain | ≥ 5.5 dBi | link margin > 3 dB at 5 000 km, FOV edge |
| Half-power beamwidth | ≥ 60° (FOV ±30°) | acquisition FOV |
| Element spacing | λ/2 = 66.6 mm | no ambiguity over ±90° (π·sinθ never exceeds π) |
| Ports | 4 separate 50 Ω | one receiver channel per element |

---

## 2. Single patch design

**Substrate: Rogers RT/duroid 5880, εr = 2.20, tanδ = 0.0009, h = 3.175 mm (125 mil).**
The first try used 1.575 mm (62 mil). The numerical check showed only about 30 MHz of S11 bandwidth and about 15 MHz of axial-ratio bandwidth, which is less than the fabrication-tolerance shift. Doubling the thickness roughly doubles both. Surface-wave efficiency stays at about 92 % because εr is low.

### 2.1 Closed form (Balanis, transmission-line model)
W = c/(2f0)·√(2/(εr+1)) = **52.67 mm**,  εeff = 2.057,  ΔL = 1.66 mm,  L = c/(2f0√εeff) − 2ΔL = **43.13 mm**.
Edge resistance Rin = 1/(2(G1+G12)) = 240 Ω, so a 50 Ω probe sits at y0 = (L/π)·acos(√(50/240)) = 15.1 mm from the edge (6.5 mm from the centre).

### 2.2 Numerical check (`beacon_design.py`)
A full transmission-line model computes S11 versus frequency. It includes slot G and B, mutual conductance, surface-wave loss, copper and dielectric loss, and the **probe inductance (+29 Ω at 3.175 mm)**. It shows the closed-form patch matching at **2.29 GHz with only −11.8 dB**. On a thick substrate, the probe inductance moves the best match off resonance. Re-tuning L and the probe position in the model gives:

| | Linear patch (learning model) | **RHCP element (used in the array)** |
|---|---|---|
| Patch | W 52.67 × L 44.14 mm | square **L = 44.31 mm** |
| Corner cut (two opposite corners, leg length) | none | **6.10 mm** (from ΔS/S = 1/(2Q), Q = 26) |
| Probe offset from centre (along x) | 8.65 mm | **7.24 mm** |
| Ground plane | 130 × 130 mm | 130 × 130 mm (single), 151 × 151 mm (array) |
| Predicted S11 < −10 dB bandwidth | 59–67 MHz | ~57 MHz |
| Predicted AR < 3 dB bandwidth | n/a | ~30 MHz |
| Directivity (infinite ground) / expected gain | 7.4 dBi / ~6.3 dBi | 7.2 dBi / **~6.0 dBi** |
| HPBW E / H plane | 89° / 77° | 89° / 80° (gain drop at 30°: 1.5 dB) |

Probe: SMA pin radius 0.635 mm, ground clearance radius 2.05 mm, modelled as an annular 50 Ω lumped port.

**HFSS calibration (2026-12-05):** the first HFSS run of the linear patch (L = 44.14 mm) dipped at 2.13 GHz, 5.3 % low. `project_config.json → hfss_calibration` stores that result, and `beacon_design.py` now scales both patches' effective length by 2.13/2.25. Current values: linear L = 41.61 mm, probe 8.10 mm; CP L = 41.77 mm, cut 5.78 mm, probe 6.77 mm; ground 127 mm (array 148 mm).

**Expect HFSS to differ from the analytical models.** Analytical models can't capture the finite ground or the exact probe current. That is normal, and it is why the script adds `--tune` sweeps (Lp ±1.5 mm in 0.25 mm steps, cut ±2 mm). After HFSS, write the tuned Lp, cut and xp back into `project_config.json`.

![S11](results/s11_tl_model.png)

---

## 3. 2×2 AoA array

```
  +y
   P3 ●──── d ────● P4         d = 66.62 mm (λ/2) in x and y
      │           │            all four elements identical, same orientation
      d           d            (no sequential rotation: it would add 90° steps to the AoA phases)
      │           │
   P1 ●───────────● P2   +x    phase reference = array centre
```

Direction cosines u = sinθ·cosφ, v = sinθ·sinφ:

- Δφx = φ2 − φ1 (and φ4 − φ3) = k·d·u = **π·u**
- Δφy = φ3 − φ1 (and φ4 − φ2) = k·d·v = **π·v**
- Inverse: θ = asin(√(u²+v²)), φ = atan2(v, u)

Because |π·u| ≤ π for every visible direction, the array is **unambiguous over the whole hemisphere**. A wider spacing would be more sensitive but would alias beyond some angle.

Mutual coupling and the finite ground bend these straight lines by a few degrees. `aoa_from_hfss.py` takes the four HFSS **embedded element patterns** (one port excited, the others terminated in 50 Ω). It builds a calibration table Δφ(θ, φ), compares the ideal-law error with the table-lookup error, and saves `results/aoa_cal_table.npz` for the acquisition simulation in a later step. With `--demo` (synthetic coupling, no HFSS needed) it shows about 0.93° RMS uncalibrated and 0.32° RMS calibrated.

![AoA](results/aoa_accuracy.png)

---

## 4. Running it

### 4.1 Python only (any PC)
```bash
pip install numpy scipy matplotlib
python design/beacon_design.py        # writes dimensions into project_config.json + results/
python design/aoa_from_hfss.py --demo
```

### 4.2 HFSS with PyAEDT (PC with Ansys Electronics Desktop)
```bash
pip install pyaedt                    # 0.10 or newer; the script imports ansys.aedt.core
python hfss/build_beacon_hfss.py --model linear --solve --export     # sanity check vs §2
python hfss/build_beacon_hfss.py --model cp --tune                   # tune L and cut, then edit config
python hfss/build_beacon_hfss.py --model array --solve --export      # 4-port array + far-field phases
python design/aoa_from_hfss.py                                       # calibration with real HFSS data
```
Add `--student` for AEDT Student and `--version 2025.2` to pick a version. The script was checked against the PyAEDT 1.11 API, but I could not run HFSS here. If a call fails on your version, the manual steps below build the same model.

**Pass criteria to check in HFSS:** S11 < −10 dB over 2.23–2.27 GHz or wider. AR < 3 dB at 2.25 GHz at boresight. GainRHCP ≥ 5.5 dBi. GainRHCP − GainLHCP > 15 dB at boresight (if it's the other way round, rerun with `--cut-diagonal other`). Array coupling S21, S31 < −15 dB.

### 4.3 Manual HFSS steps (fallback)
1. **Project > Insert HFSS Design**, solution type **Modal**, units mm.
2. **Project > Project/Design Variables** (Design Properties): `Lp 44.31mm`, `Wp Lp`, `cut 6.1mm`, `h 3.175mm`, `xp 7.24mm`, `rpin 0.635mm`, `rclr 2.05mm`, `Gnd 130mm` (151mm for the array), `d 66.62mm`.
3. **Material**: add `RT5880_beacon`, εr 2.2, tanδ 0.0009.
4. **Substrate**: Draw Box, position (−Gnd/2, −Gnd/2, 0), size (Gnd, Gnd, h), material RT5880_beacon.
5. **Ground**: Draw Rectangle on XY at z = 0, (−Gnd/2, −Gnd/2), size (Gnd, Gnd).
6. **Patch**: Draw Rectangle at z = h, position (−Lp/2, −Wp/2, h), size (Lp, Wp). For CP, draw two triangles with leg `cut` at corners (+Lp/2, −Wp/2) and (−Lp/2, +Wp/2), then **Modeler > Boolean > Subtract** them from the patch.
7. **Probe**: Draw Cylinder, centre (−xp, 0, 0), radius rpin, height h, material **pec**. Subtract it from the substrate with **Clone tool objects** ticked.
8. **Port**: Draw Circle at (−xp, 0, 0) with radius rclr. Subtract it from the ground. Draw another circle with radius rclr and one with radius rpin at the same centre, then subtract the small one from the big one to get an annulus. Right-click the annulus, **Assign Excitation > Lumped Port**, 50 Ω, integration line from the pin edge to the hole edge.
9. Select the ground and patch, then **Assign Boundary > Perfect E**.
10. **Draw > Region**, absolute offset 34 mm on all sides. **Assign Boundary > Radiation**.
11. **Analysis > Add Solution Setup**: 2.25 GHz, max passes 20, ΔS 0.01. Add sweeps: interpolating 2.0–2.5 GHz (501 points), and discrete 2.15–2.35 GHz (21 points) with *Save radiated fields only*.
12. **Radiation > Insert Far Field Setup > Infinite Sphere**: `FF_cuts` θ −180..180 step 1, φ 0/90. `FF_hemi` θ 0..60 step 2, φ 0..355 step 5.
13. **Validate, then Analyze All.** Results: S11 (Modal Solution Data), GainRHCP/LHCP cuts, AxialRatioValue vs Freq at θ = 0.
14. **Array**: build the single element, then select patch, probe and port sheet and use **Edit > Duplicate > Along Line** to place the four elements at (±d/2, ±d/2) with Gnd = 151 mm. Assign ports P1–P4 in the order of the diagram above.
15. **Embedded patterns for AoA**: **HFSS > Fields > Edit Sources**, set one port to 1 W and the others to 0 W. Create a Far Fields data table of `re(rERHCP)` and `im(rERHCP)` on FF_hemi at 2.25 GHz, and export it as `results/hfss/array_ff_P<i>.csv` with `;` as separator. Repeat for each port.

---

## 5. Assumptions to revisit
- Cold-start cone (3°), calibration residual (1°), Tsys (460 K, Earth in view) and Tx power (2 W) are inputs. Change them in the config and rerun.
- Copper is modelled as PEC. Finite-conductivity copper costs about 0.1 dB.
- The `optical_placeholder` numbers are only for the acquisition speed-up illustration. Step 2 (optical link budget) replaces them.
- The truncated-corner formula only gives a starting point. The final cut comes from the HFSS AR sweep.

---

## 6. HFSS results so far (AEDT Student 2025 R2.4)

| Model | Key values | Status |
|---|---|---|
| Linear patch (Lp 41.61, xp 8.1) | S11 −45.6 dB at 2.254 GHz, −10 dB BW ≈ 30 MHz, gain ≈ 8.3 dBi, HPBW ≈ 72° | pass |
| RHCP element (Lp 42.0, cut 4.4, xp 7.24) | S11 −12.5 dB at 2.25 GHz (−10 dB band 2.234–2.306 GHz), AR ≈ 3.7 dB at boresight, < 5 dB over ±60° | accepted |
| 2×2 array (`--lite`, Student mesh cap) | coupling S12/S13/S14 < −17 dB; S11 dip shifted to ≈ 2.13 GHz, adaptive passes not converged | provisional |

**Limitation to state in the report.** The full 2×2 array exceeds the Student-edition mesh limit (≈ 70 k elements). With the reduced `--lite` mesh the solution did not converge, and the resonance appears ≈ 5 % low. Most likely this is because the coarse mesh does not resolve the corner cuts: the inter-element coupling is too weak (< −17 dB) to explain such a shift. The inter-element *phase differences* used for AoA are set mainly by the 66.6 mm spacing and are much less sensitive to this. The AoA accuracy from `aoa_from_hfss.py` should therefore be quoted as a provisional value. A full licence, or two 1×2 sub-array models, would remove the caveat.

**Step 1 closed (2026-12-07).** The AoA accuracy used from here on comes from the model: σ ≈ 0.25° at boresight and 0.32° at 30° (`beacon_design.py` Monte-Carlo, with 1° residual phase calibration). This is the number later steps read from `step1_status.aoa_sigma_deg`. *Optional follow-up:* run `hfss/export_array_ff.py` on the solved array and then `design/aoa_from_hfss.py` to back the AoA number with HFSS embedded-element phases.
