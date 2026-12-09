"""
Step 2 - Optical (1550 nm) inter-satellite link budget + RF fallback + acquisition payoff
=======================================================================================

Reads project_config.json (sections: scenario, optical, rf_fallback, beacon_link, aoa, step1_status,
hfss_calibration) and produces everything the controller steps need:

  A. Optical link budget vs range (Gaussian beam, truncated aperture)          -> margin per data rate
  B. Highest sustainable optical data rate vs range
  C. Pointing loss L_p(theta_e) = exp(-2 theta_e^2 / theta_0^2) and the pointing error budget
  D. Fade (outage) probability vs pointing jitter sigma: P_out = exp(-theta_th^2 / (2 sigma^2))
     -> this is the P(link loss) term in the latency-aware controller's E[delay]
  E. RF fallback data rate vs range (S-band, HFSS-measured element gain)
  F. Acquisition beacon budget + spiral-scan time, cold start vs RF-assisted cone (ties to step 1)

Outputs: results/step2_summary.json, results/step2_*.png, and a "derived" block written back into
project_config.json under optical.derived and rf_fallback.derived.

Run:  python optical/optical_link_budget.py
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
CFG_PATH = os.path.join(ROOT, "project_config.json")
RES = os.path.join(ROOT, "results")
os.makedirs(RES, exist_ok=True)
cfg = json.load(open(CFG_PATH))

C0, H, KB_DBW = 299_792_458.0, 6.62607015e-34, -228.6
db = lambda x: 10 * np.log10(x)

op = cfg["optical"]
sc = cfg["scenario"]
lam = op["wavelength_m"]
nu = C0 / lam
ranges = np.linspace(sc["range_min_m"], sc["range_max_m"], 81)

# -----------------------------------------------------------------------------
# A. Gaussian-beam link budget
# -----------------------------------------------------------------------------
w0 = op["tx_aperture_m"] / 2 / op["gaussian_truncation_ratio"]   # 1/e^2 waist radius
theta0 = lam / (np.pi * w0)                                       # 1/e^2 far-field half-angle (rad)
G_tx = 8 / theta0 ** 2                                            # on-axis gain of a Gaussian beam
# truncation by the aperture removes exp(-2 a^2/w0^2) of the power and slightly lowers gain
trunc_loss = 1 - np.exp(-2 * op["gaussian_truncation_ratio"] ** 2)
G_rx = (np.pi * op["rx_aperture_m"] / lam) ** 2                   # ideal circular aperture


def pointing_loss(theta_e):
    """Fraction of on-axis power received at a pointing error theta_e (rad)."""
    return np.exp(-2 * theta_e ** 2 / theta0 ** 2)


bias = op["static_pointing_bias_rad"]


def p_rx_dbm(R, theta_e=bias):
    fspl = 20 * np.log10(lam / (4 * np.pi * R))
    return (db(op["tx_power_w"] * 1e3) + db(G_tx) + db(trunc_loss) + db(G_rx) + fspl
            - op["tx_optics_loss_db"] - op["rx_optics_loss_db"] - op["rx_coupling_loss_db"]
            + db(pointing_loss(theta_e)))


def p_req_dbm(rate):
    return db(op["rx_sensitivity_photons_per_bit"] * H * nu * rate * 1e3)


prx = p_rx_dbm(ranges)
margins = {f"{r/1e9:g} Gbps": prx - p_req_dbm(r) for r in op["data_rates_bps"]}

# -----------------------------------------------------------------------------
# B. Highest rate with >= required margin
# -----------------------------------------------------------------------------
def best_rate(R):
    m = p_rx_dbm(R)
    ok = [r for r in op["data_rates_bps"] if m - p_req_dbm(r) >= op["required_margin_db"]]
    return max(ok) if ok else 0.0


best = np.array([best_rate(R) for R in ranges])
# continuous capacity-style curve for the simulator: rate that leaves exactly the required margin
rate_cont = 10 ** ((prx - op["required_margin_db"]) / 10) * 1e-3 / (op["rx_sensitivity_photons_per_bit"] * H * nu)

# -----------------------------------------------------------------------------
# C/D. Pointing budget and fade probability
# -----------------------------------------------------------------------------
def allowed_error(margin_db):
    """Pointing error that eats exactly `margin_db` of link margin."""
    return theta0 * np.sqrt(margin_db * np.log(10) / 20)


def outage_prob(sigma, margin_db):
    """Radial pointing error ~ Rayleigh(sigma) (2-axis Gaussian jitter, zero mean).
    The link fades (BER above target) when the pointing loss exceeds the available margin,
    i.e. when theta_e > theta_th(margin). margin_db = full margin above sensitivity at zero error."""
    th = allowed_error(margin_db)
    return np.exp(-th ** 2 / (2 * sigma ** 2))


sigmas = np.linspace(0.5e-6, 15e-6, 300)
ref_cases = []
for R in (sc["range_min_m"], sc["range_max_m"]):
    for r in op["data_rates_bps"]:
        m = p_rx_dbm(R, 0.0) - p_req_dbm(r)
        if m > op["required_margin_db"]:
            ref_cases.append((R, r, m))

# -----------------------------------------------------------------------------
# E. RF fallback (S-band) using the HFSS element gain from step 1
# -----------------------------------------------------------------------------
bl, rf = cfg["beacon_link"], cfg["rf_fallback"]
g_el = cfg.get("step1_status", {}).get("measured_element_gain_dBi", 6.0)
f_rf = bl["freq_center_hz"]
Tsys = bl["antenna_temp_k"] + (10 ** (bl["rx_noise_figure_db"] / 10) - 1) * 290


def rf_cn0(R, off_axis_loss_db=0.0):
    fspl = 20 * np.log10(4 * np.pi * R * f_rf / C0)
    eirp = db(bl["tx_power_w"]) - bl["tx_line_loss_db"] + g_el - off_axis_loss_db
    g_rx = g_el + rf["rx_array_combining_gain_db"] - off_axis_loss_db
    prx = eirp - fspl + g_rx - bl["rx_line_loss_db"] - bl["polarization_loss_db"]
    return prx - KB_DBW - db(Tsys)


def rf_rate(cn0):
    req = rf["required_ebn0_db"] + rf["implementation_loss_db"] + rf["required_margin_db"]
    return 10 ** ((cn0 - req) / 10)


edge_loss = 2.5  # dB per end at 30 deg, from the HFSS gain cut (72 deg HPBW)
rf_bore = rf_rate(rf_cn0(ranges))
rf_edge = rf_rate(rf_cn0(ranges, edge_loss))

# -----------------------------------------------------------------------------
# F. Acquisition: wide beacon laser + spiral scan
# -----------------------------------------------------------------------------
ab = op["acq_beacon"]
th_acq = ab["divergence_full_rad"] / 2                 # 1/e^2 half-angle
G_acq = 8 / th_acq ** 2


def acq_margin_db(R):
    fspl = 20 * np.log10(lam / (4 * np.pi * R))
    p = (db(ab["power_w"]) + db(G_acq) + db(G_rx) + fspl - op["tx_optics_loss_db"]
         - op["rx_optics_loss_db"])
    return p - db(ab["detector_sensitivity_w"])


def scan_time(cone_half_deg):
    step = ab["divergence_full_rad"] * ab["scan_overlap_factor"]
    n = np.pi * np.radians(cone_half_deg) ** 2 / step ** 2
    return n * ab["dwell_time_per_spot_s"], n


ao = cfg["aoa"]
aoa_sigma = cfg.get("step1_status", {}).get("aoa_sigma_deg", ao["target_cone_3sigma_deg"] / 3)
cone_cold = ao["cold_start_cone_3sigma_deg"]
cone_rf = 3 * aoa_sigma
t_cold, n_cold = scan_time(cone_cold)
t_rf, n_rf = scan_time(cone_rf)
# expected time to hit the target = half the full scan on average (uniform position in the cone)
acq = {
    "acq_beacon_margin_dB_at_max_range": float(acq_margin_db(sc["range_max_m"])),
    "cold_cone_3sigma_deg": cone_cold, "rf_cone_3sigma_deg": cone_rf,
    "spots_cold": float(n_cold), "spots_rf": float(n_rf),
    "full_scan_time_cold_s": float(t_cold), "full_scan_time_rf_s": float(t_rf),
    "mean_acq_time_cold_s": float(t_cold / 2), "mean_acq_time_rf_s": float(t_rf / 2),
    "speed_up": float(t_cold / t_rf),
}

# -----------------------------------------------------------------------------
# Summary + write back
# -----------------------------------------------------------------------------
idx = {k: int(np.argmin(np.abs(ranges - v))) for k, v in (("min", sc["range_min_m"]), ("max", sc["range_max_m"]))}
summary = {
    "beam": {"w0_mm": w0 * 1e3, "theta0_half_urad": theta0 * 1e6, "full_divergence_urad": 2 * theta0 * 1e6,
             "G_tx_dBi": float(db(G_tx)), "truncation_loss_dB": float(db(trunc_loss)), "G_rx_dBi": float(db(G_rx))},
    "prx_dBm": {"1000km": float(prx[idx["min"]]), "5000km": float(prx[idx["max"]])},
    "required_dBm": {f"{r/1e9:g} Gbps": float(p_req_dbm(r)) for r in op["data_rates_bps"]},
    "margin_dB": {k: {"1000km": float(v[idx["min"]]), "5000km": float(v[idx["max"]])} for k, v in margins.items()},
    "best_rate_Gbps": {"1000km": best[idx["min"]] / 1e9, "5000km": best[idx["max"]] / 1e9},
    "pointing": {
        "loss_at_bias_dB": float(db(pointing_loss(bias))),
        "error_for_3dB_loss_urad": float(allowed_error(3.0) * 1e6),
        "error_for_1dB_loss_urad": float(allowed_error(1.0) * 1e6),
        "formula": "L_p = exp(-2 theta_e^2/theta0^2);  P_out(sigma, M) = exp(-theta_th(M)^2/(2 sigma^2)), theta_th = theta0*sqrt(M ln10/20)",
    },
    "outage_examples": {
        f"{R/1e6:g}e3km_{r/1e9:g}Gbps_margin{m:.1f}dB": {
            f"sigma_{s}urad": float(outage_prob(s * 1e-6, m))
            for s in (1, 2, 4, 6)}
        for (R, r, m) in ref_cases},
    "rf_fallback": {
        "Tsys_K": Tsys, "element_gain_dBi": g_el,
        "cn0_dBHz": {"1000km_boresight": float(rf_cn0(sc["range_min_m"])), "5000km_FOV_edge": float(rf_cn0(sc["range_max_m"], edge_loss))},
        "rate_kbps": {"1000km_boresight": float(rf_bore[idx["min"]] / 1e3), "5000km_boresight": float(rf_bore[idx["max"]] / 1e3),
                      "5000km_FOV_edge": float(rf_edge[idx["max"]] / 1e3)},
    },
    "acquisition": acq,
}
json.dump(summary, open(os.path.join(RES, "step2_summary.json"), "w"), indent=2)

cfg["optical"]["derived"] = {
    "theta0_half_rad": float(theta0), "G_tx_dBi": round(float(db(G_tx)), 2), "G_rx_dBi": round(float(db(G_rx)), 2),
    "prx_dBm_1000km": round(float(prx[idx['min']]), 2), "prx_dBm_5000km": round(float(prx[idx['max']]), 2),
    "best_rate_bps_1000km": float(best[idx['min']]), "best_rate_bps_5000km": float(best[idx['max']]),
    "pointing_error_3dB_rad": float(allowed_error(3.0)),
    "acq_mean_time_cold_s": round(acq["mean_acq_time_cold_s"], 2), "acq_mean_time_rf_s": round(acq["mean_acq_time_rf_s"], 2),
}
cfg["rf_fallback"]["derived"] = {
    "rate_bps_1000km_boresight": float(rf_bore[idx['min']]), "rate_bps_5000km_boresight": float(rf_bore[idx['max']]),
    "rate_bps_5000km_fov_edge": float(rf_edge[idx['max']]),
}
json.dump(cfg, open(CFG_PATH, "w"), indent=2)

# ---- plots ----
km = ranges / 1e3
fig, ax = plt.subplots(figsize=(7, 4))
for k, v in margins.items():
    ax.plot(km, v, label=k)
ax.axhline(op["required_margin_db"], color="k", ls=":", lw=1, label="required margin")
ax.set_xlabel("range (km)"); ax.set_ylabel("link margin (dB)"); ax.grid(alpha=0.3); ax.legend(fontsize=8)
ax.set_title(f"1550 nm ISL margin, {op['tx_power_w']} W, {op['tx_aperture_m']*100:.0f} cm apertures")
fig.tight_layout(); fig.savefig(os.path.join(RES, "step2_optical_margin.png"), dpi=150)

fig, ax = plt.subplots(figsize=(7, 4))
ax.semilogy(km, rate_cont, label="optical: rate at required margin")
ax.semilogy(km, best, drawstyle="steps-post", label="optical: highest standard rate")
ax.semilogy(km, rf_bore, label="RF fallback (boresight)")
ax.semilogy(km, rf_edge, "--", label="RF fallback (30 deg off-axis)")
ax.set_xlabel("range (km)"); ax.set_ylabel("data rate (bit/s)"); ax.grid(alpha=0.3, which="both"); ax.legend(fontsize=8)
ax.set_title("Optical vs RF fallback data rate")
fig.tight_layout(); fig.savefig(os.path.join(RES, "step2_rates.png"), dpi=150)

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
te = np.linspace(0, 40e-6, 400)
ax[0].plot(te * 1e6, db(pointing_loss(te)))
ax[0].axhline(-3, color="k", ls=":", lw=1)
ax[0].set_xlabel("pointing error (urad)"); ax[0].set_ylabel("pointing loss (dB)"); ax[0].grid(alpha=0.3)
ax[0].set_title(f"Pointing loss (beam half-angle {theta0*1e6:.1f} urad)")
for (R, r, m) in ref_cases[:: max(1, len(ref_cases) // 4)]:
    ax[1].semilogy(sigmas * 1e6, outage_prob(sigmas, m),
                   label=f"{R/1e3:.0f} km, {r/1e9:g} Gbps (margin {m:.1f} dB)")
ax[1].set_ylim(1e-6, 1); ax[1].set_xlabel("RMS jitter per axis sigma (urad)"); ax[1].set_ylabel("P(fade)")
ax[1].grid(alpha=0.3, which="both"); ax[1].legend(fontsize=7); ax[1].set_title("Fade probability vs jitter")
fig.tight_layout(); fig.savefig(os.path.join(RES, "step2_pointing.png"), dpi=150)

if __name__ == "__main__":
    print(json.dumps(summary, indent=2))
