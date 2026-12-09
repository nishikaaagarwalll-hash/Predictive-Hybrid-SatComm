"""
AoA calibration and accuracy from HFSS embedded-element far fields (2x2 array)
=============================================================================

Input : results/hfss/array_ff_P1..P4.csv  written by  hfss/build_beacon_hfss.py --model array --solve --export
        (or --demo to run on synthetic data from the cavity model, no HFSS needed)
Output: results/aoa_cal_table.npz  (theta, phi grids + measured phase differences)  -> reused by the
        acquisition simulation in a later step
        results/aoa_hfss_errors.png and printed statistics

Method
  Ideal 2-element interferometer law (d = lambda/2):
      dphi_x = phi_P2 - phi_P1 (and P4 - P3) = k d sin(theta) cos(phi)
      dphi_y = phi_P3 - phi_P1 (and P4 - P2) = k d sin(theta) sin(phi)
  Real array: mutual coupling + finite ground bend these curves. We compare
      (a) uncalibrated:  invert the ideal law
      (b) calibrated:    look the measured (dphi_x, dphi_y) up in the HFSS table (nearest grid point,
                         then a local least-squares refinement)
  and add receiver noise + residual calibration error from project_config.json.

Usage:  python design/aoa_from_hfss.py            (needs the 4 HFSS CSV files)
        python design/aoa_from_hfss.py --demo
"""
import argparse
import csv
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
cfg = json.load(open(os.path.join(ROOT, "project_config.json")))
RES = os.path.join(ROOT, "results")
HF = os.path.join(RES, "hfss")

ap = argparse.ArgumentParser()
ap.add_argument("--demo", action="store_true", help="synthetic far fields (no HFSS)")
args = ap.parse_args()

C0 = 299_792_458.0
f0 = cfg["beacon_link"]["freq_center_hz"]
k = 2 * np.pi * f0 / C0
d = cfg["antenna"]["array_mm"]["spacing_x"] * 1e-3
pos = np.array([[-d / 2, -d / 2], [d / 2, -d / 2], [-d / 2, d / 2], [d / 2, d / 2]])  # P1..P4
fov = cfg["aoa"]["fov_half_angle_deg"]


def read_hfss_csv(path):
    """Parse a PyAEDT SolutionData CSV (';' separated). Returns theta_deg, phi_deg, complex field."""
    with open(path, newline="") as fh:
        rows = list(csv.reader(fh, delimiter=";"))
    head = [h.strip() for h in rows[0]]
    data = np.array([[float(x) for x in r] for r in rows[1:] if r])

    def col(*keys):
        for i, h in enumerate(head):
            if all(kk.lower() in h.lower() for kk in keys):
                return data[:, i]
        raise KeyError(f"{keys} not in header {head}")

    th, ph = col("theta"), col("phi")
    if np.abs(th).max() <= 3.2 and np.abs(ph).max() <= 6.3:  # radians -> degrees
        th, ph = np.degrees(th), np.degrees(ph)
    re = col("re(")
    im = col("im(")
    return th, ph, re + 1j * im


def grid(th, ph, val):
    """Arrange scattered (theta, phi) samples on a regular grid."""
    ths, phs = np.unique(np.round(th, 6)), np.unique(np.round(ph, 6))
    G = np.full((ths.size, phs.size), np.nan, dtype=complex)
    it = np.searchsorted(ths, np.round(th, 6))
    ip = np.searchsorted(phs, np.round(ph, 6))
    G[it, ip] = val
    return ths, phs, G


if args.demo:
    # synthetic embedded patterns: ideal geometric phase + a smooth coupling-like phase distortion
    ths = np.arange(0, 61, 2.0)
    phs = np.arange(0, 360, 5.0)
    T, P = np.meshgrid(np.radians(ths), np.radians(phs), indexing="ij")
    u, v = np.sin(T) * np.cos(P), np.sin(T) * np.sin(P)
    rng = np.random.default_rng(0)
    E = []
    for i, (x, y) in enumerate(pos):
        # edge elements "see" their neighbours: phase bends by up to ~8 deg towards the array edge
        outward = np.arctan2(y, x)
        distort = np.radians(8.0) * np.sin(T) ** 1.5 * np.cos(P - outward) + np.radians(2.0) * rng.standard_normal()
        amp = np.cos(T) ** 0.8
        E.append(amp * np.exp(1j * (k * (x * u + y * v) + distort)))
    E = np.array(E)
    src = "DEMO (synthetic coupling model)"
else:
    E = []
    for i in range(1, 5):
        f = os.path.join(HF, f"array_ff_P{i}.csv")
        if not os.path.exists(f):
            raise SystemExit(f"Missing {f}. Run the HFSS build with --model array --solve --export, or use --demo.")
        th, ph, val = read_hfss_csv(f)
        ths, phs, G = grid(th, ph, val)
        E.append(G)
    E = np.array(E)
    T, P = np.meshgrid(np.radians(ths), np.radians(phs), indexing="ij")
    u, v = np.sin(T) * np.cos(P), np.sin(T) * np.sin(P)
    src = "HFSS embedded element patterns"

ph_el = np.angle(E)
wrap = lambda a: (a + np.pi) % (2 * np.pi) - np.pi
dphx = wrap(0.5 * (wrap(ph_el[1] - ph_el[0]) + wrap(ph_el[3] - ph_el[2])))
dphy = wrap(0.5 * (wrap(ph_el[2] - ph_el[0]) + wrap(ph_el[3] - ph_el[1])))

# ideal-law deviation (systematic error before calibration)
ideal_x, ideal_y = k * d * u, k * d * v
dev_x = np.degrees(wrap(dphx - ideal_x))
dev_y = np.degrees(wrap(dphy - ideal_y))


def invert_ideal(dx, dy):
    uu, vv = dx / (k * d), dy / (k * d)
    s = np.clip(np.hypot(uu, vv), 0, 1)
    return np.degrees(np.arcsin(s)), np.degrees(np.arctan2(vv, uu))


def angle_between(t1, p1, t2, p2):
    t1, p1, t2, p2 = map(np.radians, (t1, p1, t2, p2))
    c = np.sin(t1) * np.sin(t2) * np.cos(p1 - p2) + np.cos(t1) * np.cos(t2)
    return np.degrees(np.arccos(np.clip(c, -1, 1)))


table = np.stack([dphx.ravel(), dphy.ravel()], axis=1)
Tdeg, Pdeg = np.degrees(T).ravel(), np.degrees(P).ravel()


def invert_table(dx, dy):
    """Nearest neighbour in the HFSS table, refined by inverse-distance weighting of the 4 nearest."""
    dist = np.hypot(wrap(table[:, 0] - dx), wrap(table[:, 1] - dy))
    idx = np.argsort(dist)[:4]
    w = 1 / (dist[idx] + 1e-9)
    # average in direction-cosine space to avoid phi wrap problems
    uu = np.sum(w * np.sin(np.radians(Tdeg[idx])) * np.cos(np.radians(Pdeg[idx]))) / w.sum()
    vv = np.sum(w * np.sin(np.radians(Tdeg[idx])) * np.sin(np.radians(Pdeg[idx]))) / w.sum()
    return np.degrees(np.arcsin(min(np.hypot(uu, vv), 1))), np.degrees(np.arctan2(vv, uu))


# Monte-Carlo over the FOV with receiver noise + residual calibration error
summ = json.load(open(os.path.join(RES, "design_summary.json")))
sig_noise = np.radians(summ["B_G_aoa"]["noise_sigma_dphi_deg_worst"]) / np.sqrt(2)  # 2 baselines averaged
sig_cal = np.radians(cfg["aoa"]["phase_cal_residual_deg"]) / np.sqrt(2)
rng = np.random.default_rng(2)
mask = (np.degrees(T) <= fov)
ii = np.argwhere(mask)
err_unc, err_cal, th_list = [], [], []
for (a, b) in ii[:: max(1, len(ii) // 600)]:
    for _ in range(5):
        nx = rng.normal(0, np.hypot(sig_noise, sig_cal))
        ny = rng.normal(0, np.hypot(sig_noise, sig_cal))
        mx, my = wrap(dphx[a, b] + nx), wrap(dphy[a, b] + ny)
        t_u, p_u = invert_ideal(mx, my)
        t_c, p_c = invert_table(mx, my)
        t0, p0 = np.degrees(T[a, b]), np.degrees(P[a, b])
        err_unc.append(angle_between(t_u, p_u, t0, p0))
        err_cal.append(angle_between(t_c, p_c, t0, p0))
        th_list.append(t0)
err_unc, err_cal, th_list = map(np.array, (err_unc, err_cal, th_list))

res = {
    "source": src,
    "max_ideal_law_phase_deviation_deg_in_FOV": float(np.nanmax(np.abs(np.r_[dev_x[mask], dev_y[mask]]))),
    "rms_error_uncalibrated_deg": float(np.sqrt(np.mean(err_unc ** 2))),
    "rms_error_calibrated_deg": float(np.sqrt(np.mean(err_cal ** 2))),
    "p99_error_calibrated_deg": float(np.percentile(err_cal, 99)),
    "target_1sigma_deg": cfg["aoa"]["target_cone_3sigma_deg"] / 3,
    "note": "Calibrated error includes table-grid quantisation (2 deg x 5 deg grid); refine FF_hemi for a final run.",
}
print(json.dumps(res, indent=2))
json.dump(res, open(os.path.join(RES, "aoa_hfss_summary.json"), "w"), indent=2)
np.savez(os.path.join(RES, "aoa_cal_table.npz"), theta_deg=np.degrees(T), phi_deg=np.degrees(P),
         dphi_x_rad=dphx, dphi_y_rad=dphy, source=src)

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
cuts = [0, 45, 90]
for pc in cuts:
    j = np.argmin(np.abs(np.degrees(P[0]) - pc))
    ax[0].plot(np.degrees(T[:, j]), dev_x[:, j], label=f"dphi_x deviation, phi={pc}")
ax[0].set_xlabel("theta (deg)"); ax[0].set_ylabel("measured - ideal (deg)"); ax[0].grid(alpha=0.3)
ax[0].set_title("Phase-law deviation (what calibration removes)"); ax[0].legend(fontsize=8)
bins = np.arange(0, fov + 5, 5)
for e, lab in ((err_unc, "ideal law (uncalibrated)"), (err_cal, "HFSS table (calibrated)")):
    rms = [np.sqrt(np.mean(e[(th_list >= b0) & (th_list < b0 + 5)] ** 2)) for b0 in bins[:-1]]
    ax[1].plot(bins[:-1] + 2.5, rms, "o-", label=lab)
ax[1].axhline(res["target_1sigma_deg"], color="g", ls="--", label="target 1-sigma")
ax[1].set_xlabel("theta (deg)"); ax[1].set_ylabel("RMS pointing error (deg)"); ax[1].grid(alpha=0.3)
ax[1].legend(fontsize=8); ax[1].set_title(f"AoA error vs angle ({src})")
fig.tight_layout(); fig.savefig(os.path.join(RES, "aoa_hfss_errors.png"), dpi=150)
