"""
Step 1 - RF beacon antenna and 2x2 AoA array: system derivation + patch design
==============================================================================

What this script does (all numbers come from ../project_config.json):

  A. Beacon link budget at S-band vs X-band  -> justifies the band choice
  B. AoA requirement from the optical search cone -> phase accuracy needed
  C. Closed-form rectangular patch (Balanis, transmission-line model)
  D. Numerical check: full transmission-line (TL) model of the probe-fed patch,
     S11 vs frequency, then fine-tune L and the probe offset so S11 is minimum
     exactly at f0 (HFSS will still shift it by ~1 %, see README)
  E. Circularly-polarised (RHCP) truncated-corner square patch for the array
  F. Radiation pattern / directivity / beamwidth from the two-slot model
  G. 2x2 array: spacing, ambiguity check, phase->angle law, Monte-Carlo AoA error
  H. Payoff: optical spiral-scan time with and without RF assistance

Outputs:
  - writes the final antenna dimensions into project_config.json ("antenna")
  - results/design_summary.json  (every derived number)
  - results/*.png                 (plots)

Run:  python design/beacon_design.py      (needs numpy, scipy, matplotlib)
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import integrate, optimize, special

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
CFG_PATH = os.path.join(ROOT, "project_config.json")
RES = os.path.join(ROOT, "results")
os.makedirs(RES, exist_ok=True)

C0 = 299_792_458.0
ETA0 = 376.730313
KB_DBW = -228.6  # Boltzmann constant, dBW/K/Hz

cfg = json.load(open(CFG_PATH))
summary = {}


def db(x):
    return 10 * np.log10(x)


# =============================================================================
# F (needed early). Two-slot pattern model of a patch on an infinite ground
# =============================================================================
def patch_pattern(theta, phi, W, Le, k0):
    """Normalised far field of a rectangular patch (cavity / two-slot model).
    Radiating edges are along y (width W), separated along x by Le.
    Returns (E_theta, E_phi), unnormalised."""
    X = k0 * Le / 2 * np.sin(theta) * np.cos(phi)
    Y = k0 * W / 2 * np.sin(theta) * np.sin(phi)
    af = np.cos(X) * np.sinc(Y / np.pi)  # np.sinc(x) = sin(pi x)/(pi x)
    e_th = af * np.cos(phi)
    e_ph = -af * np.cos(theta) * np.sin(phi)
    return e_th, e_ph


def directivity_and_beamwidth(W, Le, k0):
    th = np.linspace(0, np.pi / 2, 721)
    ph = np.linspace(0, 2 * np.pi, 721)
    T, P = np.meshgrid(th, ph, indexing="ij")
    et, ep = patch_pattern(T, P, W, Le, k0)
    U = np.abs(et) ** 2 + np.abs(ep) ** 2
    prad = integrate.trapezoid(integrate.trapezoid(U * np.sin(T), ph, axis=1), th)
    D = 4 * np.pi * U.max() / prad

    def hpbw(phi_cut):
        t = np.linspace(-np.pi / 2, np.pi / 2, 4001)
        et, ep = patch_pattern(np.abs(t), np.where(t < 0, phi_cut + np.pi, phi_cut), W, Le, k0)
        u = np.abs(et) ** 2 + np.abs(ep) ** 2
        u /= u.max()
        above = t[u >= 0.5]
        return np.degrees(above.max() - above.min()), t, u

    bw_e, tE, uE = hpbw(0.0)          # E-plane: phi = 0 (along feed axis)
    bw_h, tH, uH = hpbw(np.pi / 2)    # H-plane
    return D, bw_e, bw_h, (tE, uE, tH, uH)


def gain_rolloff_db(theta_deg, W, Le, k0):
    """Gain drop vs boresight, averaged over E and H planes (dB, negative)."""
    th = np.radians(theta_deg)
    out = []
    for ph in (0.0, np.pi / 2):
        et, ep = patch_pattern(th, ph, W, Le, k0)
        et0, ep0 = patch_pattern(1e-9, ph, W, Le, k0)
        out.append((np.abs(et) ** 2 + np.abs(ep) ** 2) / (np.abs(et0) ** 2 + np.abs(ep0) ** 2))
    return db(0.5 * (out[0] + out[1]))


# =============================================================================
# C. Closed-form rectangular patch (Balanis, Antenna Theory, ch. 14)
# =============================================================================
sub = cfg["substrate"]
er, h, tand = sub["eps_r"], sub["height_m"], sub["tan_delta"]
f0 = cfg["beacon_link"]["freq_center_hz"]
lam0 = C0 / f0
k0 = 2 * np.pi / lam0


def eps_eff(W):
    return (er + 1) / 2 + (er - 1) / 2 * (1 + 12 * h / W) ** -0.5


def delta_L(W):
    ee = eps_eff(W)
    return 0.412 * h * (ee + 0.3) * (W / h + 0.264) / ((ee - 0.258) * (W / h + 0.8))


def slot_G_B(W, f):
    """Self conductance (exact integral) and susceptance of one radiating slot."""
    k = 2 * np.pi * f / C0
    integrand = lambda t: (np.sin(k * W / 2 * np.cos(t)) / np.cos(t)) ** 2 * np.sin(t) ** 3
    I1, _ = integrate.quad(integrand, 1e-9, np.pi - 1e-9, limit=200)
    G = I1 / (120 * np.pi ** 2)
    B = W / (120 * (C0 / f)) * (1 - 0.636 * np.log(k * h))
    return G, B


def mutual_G12(W, L, f):
    k = 2 * np.pi * f / C0
    integrand = lambda t: (np.sin(k * W / 2 * np.cos(t)) / np.cos(t)) ** 2 * special.j0(k * L * np.sin(t)) * np.sin(t) ** 3
    I, _ = integrate.quad(integrand, 1e-9, np.pi - 1e-9, limit=200)
    return I / (120 * np.pi ** 2)


def surface_wave_eff(f):
    """Jackson & Alexopoulos (1991) radiation efficiency of a horizontal dipole on a grounded slab
    (fraction of power not lost to the TM0 surface wave)."""
    k = 2 * np.pi * f / C0
    n = np.sqrt(er)
    c1 = 1 - 1 / n ** 2 + 0.4 / n ** 4
    return 1 / (1 + 0.75 * np.pi * k * h / c1 * (1 - 1 / n ** 2) ** 3)


def jackson_q(L, W, f):
    """Closed-form total Q of a rectangular patch (Jackson & Alexopoulos 1991), incl. surface wave,
    dielectric and copper loss. Returns (Q_total, radiation_efficiency)."""
    k = 2 * np.pi * f / C0
    lam = C0 / f
    n = np.sqrt(er)
    c1 = 1 - 1 / n ** 2 + 0.4 / n ** 4
    p = 1 - 0.16605 / 20 * (k * W) ** 2 + 0.00761 * 3 / 560 * (k * W) ** 4 - 0.0914153 / 10 * (k * L) ** 2
    q_rad = 3 / 16 * er / (p * c1) * (L / W) * (lam / h)
    q_sp = q_rad * surface_wave_eff(f)          # space-wave + surface-wave
    q_c = h * np.sqrt(np.pi * f * 4e-7 * np.pi * 5.8e7)
    q = 1 / (1 / q_sp + tand + 1 / q_c)
    return q, q / q_rad


def z0_microstrip(W):
    ee = eps_eff(W)
    u = W / h
    return 120 * np.pi / (np.sqrt(ee) * (u + 1.393 + 0.667 * np.log(u + 1.444)))


W_cf = C0 / (2 * f0) * np.sqrt(2 / (er + 1))
ee_cf = eps_eff(W_cf)
dL_cf = delta_L(W_cf)
L_cf = C0 / (2 * f0 * np.sqrt(ee_cf)) - 2 * dL_cf
G1, B1 = slot_G_B(W_cf, f0)
G12 = mutual_G12(W_cf, L_cf, f0)
Rin_edge = 1 / (2 * (G1 + G12))
y0_cf = L_cf / np.pi * np.arccos(np.sqrt(cfg["feed"]["port_impedance_ohm"] / Rin_edge))

summary["C_closed_form_linear_patch"] = {
    "W_mm": W_cf * 1e3, "L_mm": L_cf * 1e3, "eps_eff": ee_cf, "delta_L_mm": dL_cf * 1e3,
    "G1_S": G1, "G12_S": G12, "Rin_edge_ohm": Rin_edge,
    "probe_offset_from_edge_mm": y0_cf * 1e3,
    "probe_offset_from_centre_mm": (L_cf / 2 - y0_cf) * 1e3,
    "lambda0_mm": lam0 * 1e3, "h_over_lambda0": h / lam0,
}

# =============================================================================
# D. Transmission-line model of the probe-fed patch (numerical validation)
# =============================================================================
a_pin = cfg["feed"]["pin_radius_m"]


def probe_reactance(f):
    """Inductive reactance of a coax probe through the substrate (Harrington/Carver)."""
    k = 2 * np.pi * f / C0
    return ETA0 * k * h / (2 * np.pi) * (np.log(2 / (k * np.sqrt(er) * a_pin)) - 0.5772)


def zin_tl(f, W, L, yp, with_probe=True):
    """Input impedance at a probe placed yp from one radiating edge.
    Patch = microstrip line (width W, length L) loaded at both ends by slot admittances.
    Losses: dielectric (tan d) and conductor via an attenuation constant."""
    ee = eps_eff(W)
    Z0 = z0_microstrip(W)
    G, B = slot_G_B(W, f)
    # corrections so the TL model's Q matches the cavity model better:
    # mutual conductance between the two slots, and power lost to surface waves
    G = (G + mutual_G12(W, L, f)) / surface_wave_eff(f)
    Ys = G + 1j * B
    lam = C0 / f
    beta = 2 * np.pi * np.sqrt(ee) / lam
    alpha_d = np.pi * er * (ee - 1) * tand / (np.sqrt(ee) * (er - 1) * lam)
    Rs = np.sqrt(np.pi * f * 4e-7 * np.pi / 5.8e7)
    alpha_c = Rs / (Z0 * W)
    gam = alpha_d + alpha_c + 1j * beta

    def y_through(Yload, l):
        YL = Yload * Z0
        return (1 / Z0) * (YL + np.tanh(gam * l)) / (1 + YL * np.tanh(gam * l))

    Y = y_through(Ys, yp) + y_through(Ys, L - yp)
    Z = 1 / Y
    if with_probe:
        Z = Z + 1j * probe_reactance(f)
    return Z


def s11_db(Z, Zref=50.0):
    return 20 * np.log10(np.abs((Z - Zref) / (Z + Zref)))


def tune(W, L_guess, y_guess, f_target):
    """Find (L, yp) that put the S11 minimum (Z = 50 + j0) at f_target."""
    def resid(p):
        L, yp = p
        Z = zin_tl(f_target, W, L, yp)
        return [Z.real - 50.0, Z.imag]
    sol = optimize.least_squares(resid, [L_guess, y_guess],
                                 bounds=([0.8 * L_guess, 0.5e-3], [1.2 * L_guess, 0.49 * L_guess]))
    return sol.x


freqs = np.linspace(2.10e9, 2.40e9, 601)


def s11_curve(W, L, yp):
    return np.array([s11_db(zin_tl(f, W, L, yp)) for f in freqs])


def bw_10db(s):
    ok = freqs[s <= -10]
    return (ok.max() - ok.min()) if ok.size else 0.0


s_cf = s11_curve(W_cf, L_cf, y0_cf)
f_min_cf = freqs[np.argmin(s_cf)]
L_t, y_t = tune(W_cf, L_cf, y0_cf, f0)
s_t = s11_curve(W_cf, L_t, y_t)

summary["D_tl_model_linear_patch"] = {
    "closed_form_S11_min_at_GHz": f_min_cf / 1e9,
    "closed_form_S11_min_dB": float(s_cf.min()),
    "closed_form_freq_error_pct": (f_min_cf - f0) / f0 * 100,
    "tuned_L_mm": L_t * 1e3, "tuned_probe_offset_from_edge_mm": y_t * 1e3,
    "tuned_S11_at_f0_dB": float(s11_db(zin_tl(f0, W_cf, L_t, y_t))),
    "tuned_BW_S11_lt_-10dB_MHz": bw_10db(s_t) / 1e6,
    "probe_reactance_at_f0_ohm": probe_reactance(f0),
}

# Quality factor from the TL model (edge admittance slope) -> used for CP cut
def q_factor(W, L):
    def Yedge(f):
        return 1 / zin_tl(f, W, L, 1e-6, with_probe=False)
    # resonance where Im(Y) = 0
    fr = optimize.brentq(lambda f: Yedge(f).imag, 0.9 * f0, 1.1 * f0)
    df = fr * 1e-4
    dB = (Yedge(fr + df).imag - Yedge(fr - df).imag) / (2 * df)
    return fr * dB / (2 * Yedge(fr).real), fr


Q_lin, fr_lin = q_factor(W_cf, L_t)

# =============================================================================
# E. RHCP truncated-corner square patch (array element)
# =============================================================================
# Square patch: W = L. Solve TL-model resonance for the square, then tune probe.
def square_resonance_err(Ls):
    Z = 1 / (1 / zin_tl(f0, Ls, Ls, 1e-6, with_probe=False))
    Y = 1 / Z
    return Y.imag


Lsq_guess = C0 / (2 * f0 * np.sqrt(eps_eff(L_cf))) - 2 * delta_L(L_cf)
Lsq = optimize.brentq(square_resonance_err, 0.9 * Lsq_guess, 1.1 * Lsq_guess)
Lsq_t, ysq_t = tune(Lsq, Lsq, 0.3 * Lsq, f0)
Q_sq_tl, fr_sq = q_factor(Lsq_t, Lsq_t)
Q_sq, eff_sq = jackson_q(Lsq_t, Lsq_t, f0)
Q_lin_j, eff_lin = jackson_q(L_t, W_cf, f0)
# Haneishi / Garg: dS/S = 1/(2 Q0), dS = area removed by two corners = c^2
corner_cut = Lsq_t / np.sqrt(2 * Q_sq)
s_sq = s11_curve(Lsq_t, Lsq_t, ysq_t)
mode_split_pct = 100 / Q_sq  # the two diagonal modes sit at f0(1 +/- 1/(2Q))

summary["E_cp_square_patch"] = {
    "side_L_mm": Lsq_t * 1e3,
    "probe_offset_from_edge_mm": ysq_t * 1e3,
    "probe_offset_from_centre_mm": (Lsq_t / 2 - ysq_t) * 1e3,
    "Q0_total_jackson": Q_sq,
    "Q0_total_tl_model": Q_sq_tl,
    "radiation_efficiency_jackson": eff_sq,
    "expected_BW_S11_lt_-10dB_MHz_jackson": 0.667 / Q_sq * f0 / 1e6,
    "corner_cut_leg_mm": corner_cut * 1e3,
    "diagonal_mode_split_pct": mode_split_pct,
    "expected_AR_lt_3dB_BW_MHz_rule_of_thumb": f0 * 0.35 / Q_sq / 1e6,
    "linear_patch_Q0_tl_model": Q_lin,
    "linear_patch_Q0_jackson": Q_lin_j,
    "linear_expected_BW_S11_lt_-10dB_MHz_jackson": 0.667 / Q_lin_j * f0 / 1e6,
    "_note": "Corner cut from dS/S = 1/(2Q0). HFSS: sweep 'cut' about +/-1.5 mm to minimise axial ratio at f0; "
             "the side L then needs a ~0.5 % trim because the cut raises the mean resonance.",
}

# =============================================================================
# F. Pattern, directivity, beamwidth
# =============================================================================
Le_lin = L_t + 2 * delta_L(W_cf)
D_lin, bwE_lin, bwH_lin, cuts_lin = directivity_and_beamwidth(W_cf, Le_lin, k0)
Le_sq = Lsq_t + 2 * delta_L(Lsq_t)
D_sq, bwE_sq, bwH_sq, cuts_sq = directivity_and_beamwidth(Lsq_t, Le_sq, k0)
eff_rad = eff_sq  # Jackson estimate (surface-wave + dielectric + copper)
G_sq_dbi = db(D_sq * eff_rad)
finite_ground_penalty_db = 0.7  # typical for a ~0.75-1 lambda ground

summary["F_pattern"] = {
    "linear_D_dBi_infinite_ground": db(D_lin), "linear_HPBW_E_deg": bwE_lin, "linear_HPBW_H_deg": bwH_lin,
    "cp_D_dBi_infinite_ground": db(D_sq), "cp_HPBW_E_deg": bwE_sq, "cp_HPBW_H_deg": bwH_sq,
    "assumed_radiation_efficiency": eff_rad,
    "expected_element_gain_dBi_finite_ground": G_sq_dbi - finite_ground_penalty_db,
    "gain_drop_at_FOV_edge_dB": float(gain_rolloff_db(cfg["aoa"]["fov_half_angle_deg"], Lsq_t, Le_sq, k0)),
    "_note": "Two-slot model ignores substrate surface waves and finite ground; HFSS typically gives 0.5-1 dB less gain and wider E-plane beam.",
}

# =============================================================================
# A. Beacon link budget (S-band vs X-band)
# =============================================================================
bl = cfg["beacon_link"]
sc = cfg["scenario"]
G_elem = G_sq_dbi - finite_ground_penalty_db
roll_edge = summary["F_pattern"]["gain_drop_at_FOV_edge_dB"]
Tsys = bl["antenna_temp_k"] + (10 ** (bl["rx_noise_figure_db"] / 10) - 1) * 290


def link(f, R, g_tx, g_rx):
    fspl = 20 * np.log10(4 * np.pi * R * f / C0)
    eirp = db(bl["tx_power_w"]) - bl["tx_line_loss_db"] + g_tx
    prx = eirp - fspl + g_rx - bl["rx_line_loss_db"] - bl["polarization_loss_db"]
    cn0 = prx - KB_DBW - db(Tsys)
    return dict(fspl_dB=fspl, eirp_dBW=eirp, prx_dBW=prx, cn0_dBHz=cn0)


budget = {}
for band, f in (("S_2.25GHz", f0), ("X_8.2GHz", 8.2e9)):
    for R in (sc["range_min_m"], sc["range_max_m"]):
        for where, g in (("boresight", G_elem), ("FOV_edge_both_ends", G_elem + roll_edge)):
            key = f"{band}|{R/1e3:.0f}km|{where}"
            budget[key] = link(f, R, g, g)
            budget[key]["margin_dB"] = budget[key]["cn0_dBHz"] - bl["required_cn0_dbhz"]

doppler_max = sc["relative_velocity_max_mps"] / C0 * f0
summary["A_link_budget"] = {
    "Tsys_K": Tsys, "element_gain_used_dBi": G_elem,
    "doppler_max_kHz": doppler_max / 1e3,
    "doppler_rate_note": "receiver must search +/- this Doppler; antenna bandwidth is irrelevant to it (kHz vs MHz)",
    "cases": budget,
}
worst_S = budget[f"S_2.25GHz|{sc['range_max_m']/1e3:.0f}km|FOV_edge_both_ends"]
worst_X = budget[f"X_8.2GHz|{sc['range_max_m']/1e3:.0f}km|FOV_edge_both_ends"]

# Bandwidth requirement: fabrication tolerance + whole allocated band preferable
de_r = 0.02
f_shift_tol = f0 * 0.5 * de_r / er
summary["A_bandwidth_requirement"] = {
    "beacon_signal_plus_doppler_kHz": 2 * doppler_max / 1e3 + 100,
    "eps_r_tolerance_shift_MHz": f_shift_tol / 1e6,
    "required_S11_lt_-10dB_BW_MHz": max(40.0, 4 * f_shift_tol / 1e6),
    "_note": "Signal itself is < 0.5 MHz. Requirement is set by tolerance: +/-0.02 eps_r and etching shift f0 by ~10 MHz, "
             "so we ask for >= 40 MHz (1.8 %) with S11 < -10 dB centred on 2.25 GHz.",
}

# =============================================================================
# B + G. AoA requirement and 2x2 array performance
# =============================================================================
ao = cfg["aoa"]
d = ao["element_spacing_lambda"] * lam0
kd = 2 * np.pi * d / lam0
sigma_target_deg = ao["target_cone_3sigma_deg"] / 3
theta_fov = np.radians(ao["fov_half_angle_deg"])
# sigma_theta = sigma_dphi / (k d cos theta);   4 elements -> 2 baselines per axis -> /sqrt(2)
req_sigma_dphi_deg = np.degrees(np.radians(sigma_target_deg) * kd * np.cos(theta_fov)) * np.sqrt(2)

def snapshot_snr(cn0_dbhz):
    return 10 ** ((cn0_dbhz - db(1 / bl["coherent_integration_s"])) / 10)

M = bl["aoa_observation_time_s"] / bl["coherent_integration_s"]


def sigma_dphi_noise_deg(cn0_dbhz):
    # phase-difference variance of two channels each with snapshot SNR rho: 1/rho per snapshot
    return np.degrees(np.sqrt(1 / (snapshot_snr(cn0_dbhz) * M)))


sig_noise_worst = sigma_dphi_noise_deg(worst_S["cn0_dBHz"])
sig_cal = ao["phase_cal_residual_deg"]
sig_tot_worst = np.hypot(sig_noise_worst, sig_cal)
sigma_theta_worst = np.degrees(np.radians(sig_tot_worst) / (kd * np.cos(theta_fov)) / np.sqrt(2))

# Ambiguity: |k d sin(theta)| must stay < pi for all theta in visible space
max_unamb_deg = 90.0 if kd <= np.pi + 1e-12 else np.degrees(np.arcsin(np.pi / kd))

summary["B_G_aoa"] = {
    "element_spacing_mm": d * 1e3,
    "k_d_rad": kd,
    "phase_law": "dphi_x = k d sin(theta) cos(phi) = pi*u ;  dphi_y = k d sin(theta) sin(phi) = pi*v  (d = lambda/2)",
    "inverse": "u = dphi_x/(k d), v = dphi_y/(k d);  theta = asin(sqrt(u^2+v^2)), phi = atan2(v,u)",
    "unambiguous_up_to_deg": max_unamb_deg,
    "target_sigma_deg": sigma_target_deg,
    "required_sigma_dphi_per_pair_deg_at_FOV_edge": req_sigma_dphi_deg,
    "snapshots_M": M,
    "worst_case_cn0_dBHz": worst_S["cn0_dBHz"],
    "noise_sigma_dphi_deg_worst": sig_noise_worst,
    "cal_sigma_dphi_deg": sig_cal,
    "predicted_sigma_theta_deg_worst": sigma_theta_worst,
    "meets_target": bool(sigma_theta_worst <= sigma_target_deg),
    "uncalibrated_example_sigma_theta_deg_with_8deg_phase_error": np.degrees(np.radians(np.hypot(sig_noise_worst, 8.0)) / (kd * np.cos(theta_fov)) / np.sqrt(2)),
}

# Monte-Carlo of the actual estimator over the FOV (worst-case range, cut phi = 0)
rng = np.random.default_rng(1)
thetas = np.linspace(0, ao["fov_half_angle_deg"], 31)
mc_rms = []
for t in thetas:
    cn0 = worst_S["cn0_dBHz"] - bl["polarization_loss_db"] * 0 + gain_rolloff_db(t, Lsq_t, Le_sq, k0) * 2 - roll_edge * 2
    snr = snapshot_snr(cn0)
    u_true = np.sin(np.radians(t))
    N = 4000
    # element positions (x,y) in units of d, centred
    pos = np.array([[-0.5, -0.5], [0.5, -0.5], [-0.5, 0.5], [0.5, 0.5]])
    ph_true = kd * pos[:, 0] * u_true
    cal = np.radians(sig_cal / np.sqrt(2)) * rng.standard_normal((N, 4))  # per channel
    noise_ph = np.sqrt(1 / (2 * snr * M)) * rng.standard_normal((N, 4))
    ph = ph_true + cal + noise_ph
    dphix = 0.5 * ((ph[:, 1] - ph[:, 0]) + (ph[:, 3] - ph[:, 2]))
    u_hat = np.clip(dphix / kd, -1, 1)
    err = np.degrees(np.arcsin(u_hat)) - t
    mc_rms.append(np.sqrt(np.mean(err ** 2)))
mc_rms = np.array(mc_rms)
summary["B_G_aoa"]["monte_carlo_rms_error_deg_boresight"] = float(mc_rms[0])
summary["B_G_aoa"]["monte_carlo_rms_error_deg_fov_edge"] = float(mc_rms[-1])

# =============================================================================
# H. Optical acquisition payoff (provisional optical numbers)
# =============================================================================
op = cfg["optical_placeholder"]
step = op["beam_divergence_full_rad"] * op["scan_overlap_factor"]


def spiral_time(cone_half_deg):
    r = np.radians(cone_half_deg)
    n_spots = np.pi * r ** 2 / step ** 2
    return n_spots * op["dwell_time_per_spot_s"], n_spots


t_cold, n_cold = spiral_time(ao["cold_start_cone_3sigma_deg"])
cone_rf = 3 * max(mc_rms.max(), sigma_theta_worst)
t_rf, n_rf = spiral_time(cone_rf)
summary["H_acquisition_payoff"] = {
    "cold_cone_3sigma_deg": ao["cold_start_cone_3sigma_deg"], "spots_cold": n_cold, "scan_time_cold_s": t_cold,
    "rf_cone_3sigma_deg": cone_rf, "spots_rf": n_rf, "scan_time_rf_s": t_rf,
    "speed_up_factor": t_cold / t_rf,
    "_note": "Provisional: optical divergence/dwell are placeholders until step 2. The speed-up ratio (cone ratio squared) is what matters.",
}

# =============================================================================
# Write back to config (single source of truth) + summary + plots
# =============================================================================
r = lambda x: round(float(x) * 1e3, 2)

# ---- HFSS calibration: if an HFSS run of the linear patch put the S11 dip at f_hfss instead of f0,
# scale the effective length (L + 2 dL) of both patches by f_hfss/f0 (resonance ~ 1/(L + 2 dL)).
cal = cfg.get("hfss_calibration", {})
f_meas = cal.get("linear_patch_measured_dip_hz")
if f_meas:
    sc_f = f_meas / f0
    L_t = (L_t + 2 * delta_L(W_cf)) * sc_f - 2 * delta_L(W_cf)
    Lsq_t = (Lsq_t + 2 * delta_L(Lsq_t)) * sc_f - 2 * delta_L(Lsq_t)
    y_t, ysq_t = y_t * sc_f, ysq_t * sc_f
    corner_cut = corner_cut * sc_f
    summary["HFSS_calibration_applied"] = {"measured_dip_GHz": f_meas / 1e9, "scale_on_effective_length": sc_f,
                                           "L_linear_mm": L_t * 1e3, "L_cp_mm": Lsq_t * 1e3}
Lg_single = round(max(100.0, (Lsq_t + 6 * h) * 1e3 + 0.5 * lam0 * 1e3), 0)
arr_ground = round(d * 1e3 + Lsq_t * 1e3 + 2 * 20.0, 0)
cfg["antenna"]["linear_patch_mm"] = {
    "W": r(W_cf), "L": r(L_t), "probe_offset_from_centre": r(L_t / 2 - y_t),
    "ground": Lg_single, "closed_form_L": r(L_cf), "closed_form_probe_offset_from_centre": r(L_cf / 2 - y0_cf),
}
cfg["antenna"]["cp_patch_mm"] = {
    "L": r(Lsq_t), "corner_cut": r(corner_cut), "probe_offset_from_centre": r(Lsq_t / 2 - ysq_t),
    "ground": Lg_single,
}
# HFSS-tuned CP values override the analytical ones when present
ov = cfg.get("hfss_calibration", {}).get("cp_patch_override_mm")
if ov:
    cfg["antenna"]["cp_patch_mm"].update({k: v for k, v in ov.items() if not k.startswith("_")})
cfg["antenna"]["array_mm"] = {
    "spacing_x": r(d), "spacing_y": r(d), "ground": arr_ground,
    "element_order": "1:(-x,-y) 2:(+x,-y) 3:(-x,+y) 4:(+x,+y); all elements identical orientation (no sequential rotation: it would corrupt the AoA phases)",
}
cfg["antenna"]["expected"] = {
    "element_gain_dBi": round(G_elem, 1), "array_gain_if_summed_dBi": round(G_elem + 6 - 0.5, 1),
    "S11_BW_MHz_linear": round(summary["D_tl_model_linear_patch"]["tuned_BW_S11_lt_-10dB_MHz"], 1),
    "HPBW_deg": round(0.5 * (bwE_sq + bwH_sq), 0),
    "aoa_sigma_deg_worst": round(float(max(mc_rms.max(), sigma_theta_worst)), 3),
}
json.dump(cfg, open(CFG_PATH, "w"), indent=2)


def clean(o):
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (np.floating, np.integer)):
        return float(o)
    return o


json.dump(clean(summary), open(os.path.join(RES, "design_summary.json"), "w"), indent=2)

# ---- plots ----
fig, ax = plt.subplots(figsize=(7, 4))
ax.plot(freqs / 1e9, s_cf, label=f"closed-form (min at {f_min_cf/1e9:.3f} GHz)")
ax.plot(freqs / 1e9, s_t, label="TL-model tuned, linear patch")
ax.plot(freqs / 1e9, s_sq, "--", label="square patch (CP element, before corner cut)")
ax.axhline(-10, color="k", lw=0.8, ls=":")
ax.axvspan(bl["band_lo_hz"] / 1e9, bl["band_hi_hz"] / 1e9, color="0.9", zorder=0)
ax.set_xlabel("Frequency (GHz)"); ax.set_ylabel("S11 (dB)"); ax.set_ylim(-40, 0); ax.grid(alpha=0.3)
ax.legend(fontsize=8); ax.set_title("Probe-fed patch on RT/duroid 5880, TL-model prediction")
fig.tight_layout(); fig.savefig(os.path.join(RES, "s11_tl_model.png"), dpi=150)

tE, uE, tH, uH = cuts_sq
fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(np.degrees(tE), db(uE + 1e-12), label=f"E-plane (HPBW {bwE_sq:.0f} deg)")
ax.plot(np.degrees(tH), db(uH + 1e-12), label=f"H-plane (HPBW {bwH_sq:.0f} deg)")
ax.axvspan(-ao["fov_half_angle_deg"], ao["fov_half_angle_deg"], color="0.9", zorder=0, label="AoA FOV")
ax.set_ylim(-20, 1); ax.set_xlabel("theta (deg)"); ax.set_ylabel("normalised power (dB)"); ax.grid(alpha=0.3)
ax.legend(fontsize=8); ax.set_title("Element pattern, two-slot model (infinite ground)")
fig.tight_layout(); fig.savefig(os.path.join(RES, "pattern_model.png"), dpi=150)

fig, ax = plt.subplots(1, 2, figsize=(10, 4))
th = np.linspace(-90, 90, 361)
ax[0].plot(th, np.degrees(kd * np.sin(np.radians(th))))
ax[0].axhline(180, color="r", ls=":"); ax[0].axhline(-180, color="r", ls=":")
ax[0].set_xlabel("arrival angle theta in the x-z plane (deg)"); ax[0].set_ylabel("phase difference (deg)")
ax[0].set_title("d = lambda/2: unambiguous over +/-90 deg"); ax[0].grid(alpha=0.3)
ax[1].plot(thetas, mc_rms, "o-", ms=3, label="Monte-Carlo (noise + calibration)")
ax[1].axhline(sigma_target_deg, color="g", ls="--", label="target 1-sigma")
ax[1].set_xlabel("theta (deg)"); ax[1].set_ylabel("RMS AoA error (deg)"); ax[1].grid(alpha=0.3)
ax[1].set_title(f"AoA error at {sc['range_max_m']/1e6:.0f} 000 km"); ax[1].legend(fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(RES, "aoa_accuracy.png"), dpi=150)

if __name__ == "__main__":
    print(json.dumps(clean(summary), indent=2))
