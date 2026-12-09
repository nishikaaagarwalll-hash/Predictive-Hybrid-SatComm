"""
Build the RF beacon antenna in Ansys HFSS with PyAEDT  (step 1 of the hybrid RF/optical terminal)
================================================================================================

Three models, all driven by ../project_config.json (run design/beacon_design.py first):

  --model linear   single rectangular probe-fed patch (learning / sanity check vs closed form)
  --model cp       single RHCP truncated-corner square patch (the array element)
  --model array    2x2 RHCP array, 4 separate ports (one receiver channel per element, for AoA)

Usage (on a PC with AEDT installed):
    pip install pyaedt numpy             # pyaedt >= 0.10 (tested against the 1.x API)
    python hfss/build_beacon_hfss.py --model cp
    python hfss/build_beacon_hfss.py --model array --solve --export
    python hfss/build_beacon_hfss.py --model cp --tune      # adds an L / cut parametric sweep

Options:
    --version 2025.2   AEDT version to open (default: latest installed)
    --student          use AEDT Student
    --solve            run the analysis after building
    --export           (after --solve) export S-params, gain, axial ratio and per-element
                       far-field phase (embedded element patterns) to ../results/hfss/
    --tune             add Optimetrics sweeps on L and corner cut (not solved automatically)

Geometry conventions
    z = 0 ground plane (with a clearance hole per probe), substrate 0 < z < h, patch at z = h.
    Probe on the x-axis of each element at x = centre - xp (feed edge on the -x side).
    CP: corners cut on the (+x,-y)/(-x,+y) diagonal -> RHCP towards +z for this feed position
        (derived from the mode phases; if HFSS shows GainLHCP > GainRHCP at boresight, rerun
        with --cut-diagonal other).
    Array element order (matches the AoA post-processing):
        P1 (-x,-y)  P2 (+x,-y)  P3 (-x,+y)  P4 (+x,+y)   seen from +z
"""
import argparse
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
cfg = json.load(open(os.path.join(ROOT, "project_config.json")))
OUT = os.path.join(ROOT, "results", "hfss")

ap = argparse.ArgumentParser()
ap.add_argument("--model", choices=["linear", "cp", "array"], default="cp")
ap.add_argument("--version", default=None)
ap.add_argument("--student", action="store_true")
ap.add_argument("--solve", action="store_true")
ap.add_argument("--export", action="store_true")
ap.add_argument("--tune", action="store_true")
ap.add_argument("--cut-diagonal", choices=["main", "other"], default="main")
ap.add_argument("--non-graphical", action="store_true")
ap.add_argument("--lite", action="store_true",
                help="Student-edition mesh budget: fewer adaptive passes, gentler refinement, smaller air box")
ap.add_argument("--cores", type=int, default=0, help="CPU cores for the solve. 0 = use AEDT's own HPC settings (recommended, esp. Student)")
args = ap.parse_args()

os.makedirs(OUT, exist_ok=True)
LOG_PATH = os.path.join(OUT, f"run_log_{args.model}.txt")
_log = open(LOG_PATH, "w", encoding="utf-8")


def step(*msg):
    """Print a progress line to the terminal AND to results/hfss/run_log_<model>.txt"""
    line = " ".join(str(m) for m in msg)
    print(line, flush=True)
    _log.write(line + "\n")
    _log.flush()


def _excepthook(etype, value, tb):
    import traceback
    txt = "".join(traceback.format_exception(etype, value, tb))
    step("\n!!!!! SCRIPT STOPPED WITH AN ERROR !!!!!\n" + txt)
    step(f"Send this file to Claude: {LOG_PATH}")


import sys  # noqa: E402
sys.excepthook = _excepthook
step(f"[0] Starting build_beacon_hfss.py  model={args.model}  solve={args.solve}  export={args.export}")
step(f"    log file: {LOG_PATH}")

from ansys.aedt.core import Hfss  # noqa: E402  (pyaedt >= 0.10; older: from pyaedt import Hfss)

ant = cfg["antenna"]
if not ant.get("cp_patch_mm"):
    raise SystemExit("Run design/beacon_design.py first: antenna dimensions are empty in project_config.json")

sub = cfg["substrate"]
feed = cfg["feed"]
f0_ghz = cfg["beacon_link"]["freq_center_hz"] / 1e9
lam0_mm = 299.792458 / f0_ghz

step("[1] Opening / connecting to AEDT (first start can take 1-2 minutes) ...")
os.makedirs(os.path.join(ROOT, "aedt"), exist_ok=True)
hfss = Hfss(
    project=os.path.join(ROOT, "aedt", f"Beacon_{args.model}.aedt"),  # short local path, no OneDrive
    design=f"{args.model}_patch" if args.model != "array" else "aoa_array_2x2",
    solution_type="Modal",
    version=args.version,
    non_graphical=args.non_graphical,
    new_desktop=False,
    student_version=args.student,
)
hfss.modeler.model_units = "mm"
import ansys.aedt.core as _pa  # noqa: E402
step(f"    connected. PyAEDT {_pa.__version__}, AEDT {hfss.aedt_version_id}, project file: {hfss.project_file}")
step("[2] Creating variables, material and geometry ...")
mdl = hfss.modeler

# -----------------------------------------------------------------------------
# Design variables (change them in HFSS: Project Manager > design > Design Properties)
# -----------------------------------------------------------------------------
if args.model == "linear":
    p = ant["linear_patch_mm"]
    hfss["Lp"] = f"{p['L']}mm"          # resonant length (along x, feed axis)
    hfss["Wp"] = f"{p['W']}mm"          # width
    hfss["cut"] = "0mm"
    gnd = p["ground"]
    xp = p["probe_offset_from_centre"]
else:
    p = ant["cp_patch_mm"]
    hfss["Lp"] = f"{p['L']}mm"
    hfss["Wp"] = "Lp"                   # square patch for CP
    hfss["cut"] = f"{p['corner_cut']}mm"
    gnd = ant["array_mm"]["ground"] if args.model == "array" else p["ground"]
    xp = p["probe_offset_from_centre"]

hfss["h"] = f"{sub['height_m'] * 1e3}mm"
hfss["xp"] = f"{xp}mm"                                  # probe offset from patch centre
hfss["rpin"] = f"{feed['pin_radius_m'] * 1e3}mm"
hfss["rclr"] = f"{feed['ground_clearance_radius_m'] * 1e3}mm"
hfss["Gnd"] = f"{gnd}mm"                                  # square ground plane side
hfss["d"] = f"{ant['array_mm']['spacing_x']}mm"         # element spacing (array only)

# -----------------------------------------------------------------------------
# Material
# -----------------------------------------------------------------------------
mat_name = "RT5880_beacon"
if mat_name not in hfss.materials.material_keys:
    m = hfss.materials.add_material(mat_name)
    m.permittivity = sub["eps_r"]
    m.dielectric_loss_tangent = sub["tan_delta"]

# -----------------------------------------------------------------------------
# Element centres
# -----------------------------------------------------------------------------
if args.model == "array":
    centres = [("-d/2", "-d/2"), ("d/2", "-d/2"), ("-d/2", "d/2"), ("d/2", "d/2")]
    d_num = ant["array_mm"]["spacing_x"]
    centres_num = [(-d_num / 2, -d_num / 2), (d_num / 2, -d_num / 2), (-d_num / 2, d_num / 2), (d_num / 2, d_num / 2)]
else:
    centres = [("0mm", "0mm")]
    centres_num = [(0.0, 0.0)]

# -----------------------------------------------------------------------------
# Geometry
# -----------------------------------------------------------------------------
substrate = mdl.create_box(["-Gnd/2", "-Gnd/2", "0mm"], ["Gnd", "Gnd", "h"], name="Substrate", material=mat_name)
ground = mdl.create_rectangle("XY", ["-Gnd/2", "-Gnd/2", "0mm"], ["Gnd", "Gnd"], name="Ground")

patches, probes, port_sheets = [], [], []
for i, (cx, cy) in enumerate(centres, start=1):
    patch = mdl.create_rectangle("XY", [f"{cx}-Lp/2", f"{cy}-Wp/2", "h"], ["Lp", "Wp"], name=f"Patch{i}")
    if args.model != "linear":
        # two triangular corner cuts with leg length 'cut'
        if args.cut_diagonal == "main":
            corners = [("+", "-"), ("-", "+")]     # (+x,-y) and (-x,+y)
        else:
            corners = [("+", "+"), ("-", "-")]
        tris = []
        for n, (sx, sy) in enumerate(corners, start=1):
            # NOTE: AEDT object names may only contain letters, digits and '_' (no '+'/'-')
            name = f"Cut{i}_{n}"
            ox, oy = f"({cx}){sx}Lp/2", f"({cy}){sy}Wp/2"
            ix = "-" if sx == "+" else "+"
            iy = "-" if sy == "+" else "+"
            pts = [[ox, oy, "h"], [f"{ox}{ix}cut", oy, "h"], [ox, f"{oy}{iy}cut", "h"]]
            try:
                tri = mdl.create_polyline(pts, cover_surface=True, close_surface=True, name=name)
            except Exception as e:
                # fallback: plain numbers (geometry then won't follow Lp/cut sweeps)
                step(f"    parametric triangle failed ({e}); using numeric corner cut")
                sgx, sgy = (1 if sx == "+" else -1), (1 if sy == "+" else -1)
                cxn, cyn = centres_num[i - 1]
                Ln, cn, hn = p["L"], p["corner_cut"], sub["height_m"] * 1e3
                x0, y0 = cxn + sgx * Ln / 2, cyn + sgy * Ln / 2
                pts = [[x0, y0, hn], [x0 - sgx * cn, y0, hn], [x0, y0 - sgy * cn, hn]]
                tri = mdl.create_polyline(pts, cover_surface=True, close_surface=True, name=name)
            tris.append(tri)
        mdl.subtract(patch, tris, keep_originals=False)
    patches.append(patch)

    # probe (PEC pin through the substrate) at x = cx - xp
    px = f"{cx}-xp"
    probe = mdl.create_cylinder("Z", [px, cy, "0mm"], "rpin", "h", name=f"Probe{i}", material="pec")
    probes.append(probe)

    # clearance hole in the ground and an annular lumped-port sheet filling it
    hole = mdl.create_circle("XY", [px, cy, "0mm"], "rclr", name=f"Hole{i}")
    mdl.subtract(ground, hole, keep_originals=False)
    ring = mdl.create_circle("XY", [px, cy, "0mm"], "rclr", name=f"PortSheet{i}")
    pin_disc = mdl.create_circle("XY", [px, cy, "0mm"], "rpin", name=f"PinDisc{i}")
    mdl.subtract(ring, pin_disc, keep_originals=False)
    port_sheets.append(ring)

mdl.subtract(substrate, probes, keep_originals=True)   # no overlap between pin and dielectric
hfss.assign_perfecte_to_sheets([ground.name] + [pt.name for pt in patches], name="PEC_copper")

# Lumped ports: integration line from pin surface to hole edge (radial, +y direction)
rpin = feed["pin_radius_m"] * 1e3
rclr = feed["ground_clearance_radius_m"] * 1e3
for i, (ring, (cx, cy)) in enumerate(zip(port_sheets, centres_num), start=1):
    x0 = cx - xp
    hfss.lumped_port(
        assignment=ring.name,
        integration_line=[[x0, cy + rpin, 0.0], [x0, cy + rclr, 0.0]],
        impedance=feed["port_impedance_ohm"],
        name=f"P{i}",
        renormalize=True,
    )

step("[3] Geometry done. Assigning ports, PEC and radiation boundary ...")
# Air box at >= lambda/4 from every surface + radiation boundary
# lambda/4 is the usual rule; --lite uses ~lambda/5 to save mesh (still fine for gain/phase at boresight +/-60 deg)
pad = f"{np.ceil(lam0_mm / 5)}mm" if args.lite else f"{np.ceil(lam0_mm / 4)}mm"
region = mdl.create_region(pad_value=pad, pad_type="Absolute Offset", name="AirBox")
hfss.assign_radiation_boundary_to_objects(region, name="Rad")

# -----------------------------------------------------------------------------
# Solution setup and sweeps
# -----------------------------------------------------------------------------
step("[4] Creating solution setup, sweeps and far-field spheres ...")
setup = hfss.create_setup("Setup1")
setup.props["Frequency"] = f"{f0_ghz}GHz"
if args.lite:
    # keeps the array under the AEDT Student mesh limit: the mesh grows ~15 % per pass instead of 30 %
    setup.props["MaximumPasses"] = 6
    setup.props["MaxDeltaS"] = 0.03
    setup.props["MinimumConvergedPasses"] = 1
    setup.props["PercentRefinement"] = 15
else:
    setup.props["MaximumPasses"] = 20
    setup.props["MaxDeltaS"] = 0.01
    setup.props["MinimumConvergedPasses"] = 2
setup.update()
setup.create_frequency_sweep(unit="GHz", start_frequency=2.0, stop_frequency=2.5, num_of_freq_points=501,
                             name="Sweep", sweep_type="Interpolating")
setup.create_frequency_sweep(unit="GHz", start_frequency=2.15, stop_frequency=2.35, num_of_freq_points=21,
                             name="ARsweep", sweep_type="Discrete", save_fields=True, save_rad_fields=True)

# Far-field spheres: principal cuts and a full upper hemisphere grid for the AoA phase table
hfss.insert_infinite_sphere(name="FF_cuts", theta_start=-180, theta_stop=180, theta_step=1,
                            phi_start=0, phi_stop=90, phi_step=90)
hfss.insert_infinite_sphere(name="FF_hemi", theta_start=0, theta_stop=60, theta_step=2,
                            phi_start=0, phi_stop=355, phi_step=5)

# -----------------------------------------------------------------------------
# Optional tuning sweeps (Optimetrics). Pick the best values, write them back into the config.
# -----------------------------------------------------------------------------
if args.tune:
    L0 = p["L"]
    ps = hfss.parametrics.add("Lp", f"{L0 - 1.5}mm", f"{L0 + 1.5}mm", "0.25mm", variation_type="LinearStep", name="Tune_L")
    if args.model != "linear":
        c0 = p["corner_cut"]
        hfss.parametrics.add("cut", f"{max(c0 - 2, 1)}mm", f"{c0 + 2}mm", "0.5mm", variation_type="LinearStep", name="Tune_cut")

# -----------------------------------------------------------------------------
# Solve and export
# -----------------------------------------------------------------------------
hfss.save_project()
step("[5] Validation check ...")
try:
    step("    validation passed:", hfss.validate_simple())
except Exception as e:
    step("    validation check skipped:", e)

if args.solve:
    step("[6] SOLVING Setup1 now. AEDT shows progress at the bottom right; this takes minutes.")
    ok = hfss.analyze_setup("Setup1", cores=args.cores) if args.cores else hfss.analyze_setup("Setup1", use_auto_settings=True)
    step("    analyze_setup returned:", ok)
    if not ok:
        step("    retrying with hfss.analyze() ...")
        ok = hfss.analyze(setup="Setup1")
        step("    analyze returned:", ok)
    hfss.save_project()
    # proof that a solution exists: read S11 directly
    try:
        sd = hfss.post.get_solution_data("dB(S(P1,P1))", "Setup1 : Sweep")
        fr, s11 = sd.get_expression_data("dB(S(P1,P1))")
        i = int(np.argmin(s11))
        step(f"    SOLVED. S11 minimum = {s11[i]:.1f} dB at {fr[i]:.4f} GHz")
    except Exception as e:
        step("    !! No S-parameter solution found after solving:", e)
        step("    -> In AEDT: View > Message Manager and View > Progress; also right-click Setup1 > Analyze manually.")
else:
    step("[6] NOT solving (no --solve flag). In AEDT: right-click Analysis > Setup1 > Analyze.")

# -----------------------------------------------------------------------------
# Reports (each one in try/except so a report problem can never stop the script)
# -----------------------------------------------------------------------------
def safe_report(*a, **kw):
    try:
        r = hfss.post.create_report(*a, **kw)
        step("    report created:", kw.get("plot_name"))
        return r
    except Exception as e:
        step("    report", kw.get("plot_name"), "could not be created:", e)


step("[7] Creating result reports ...")
ports = [f"P{i}" for i in range(1, len(centres) + 1)]
s_exprs = [f"dB(S({ports[0]},{q}))" for q in ports]
safe_report(s_exprs, "Setup1 : Sweep", primary_sweep_variable="Freq", plot_name="S_params_dB")
safe_report([f"re(Z({ports[0]},{ports[0]}))", f"im(Z({ports[0]},{ports[0]}))"], "Setup1 : Sweep",
                        primary_sweep_variable="Freq", plot_name="Zin_P1")
gain_exprs = ["dB(GainTotal)"] if args.model == "linear" else ["dB(GainRHCP)", "dB(GainLHCP)"]
safe_report(gain_exprs, "Setup1 : LastAdaptive", primary_sweep_variable="Theta",
                        variations={"Theta": ["All"], "Phi": ["All"], "Freq": [f"{f0_ghz}GHz"]},
                        report_category="Far Fields", context="FF_cuts", plot_name="Gain_cuts")
if args.model != "linear":
    safe_report(["dB(AxialRatioValue)"], "Setup1 : ARsweep", primary_sweep_variable="Freq",
                            variations={"Freq": ["All"], "Theta": ["0deg"], "Phi": ["0deg"]},
                            report_category="Far Fields", context="FF_cuts", plot_name="AxialRatio_boresight")
if args.model == "array":
    safe_report(["ang_deg(rERHCP)"], "Setup1 : LastAdaptive", primary_sweep_variable="Theta",
                            variations={"Theta": ["All"], "Phi": ["0deg"], "Freq": [f"{f0_ghz}GHz"]},
                            report_category="Far Fields", context="FF_cuts", plot_name="Phase_RHCP_phi0")

hfss.save_project()


if args.solve and args.export:
    step("[8] Exporting results to", OUT)
    tag = args.model
    hfss.export_touchstone(setup="Setup1", sweep="Sweep", output_file=os.path.join(OUT, f"{tag}.s{len(ports)}p"))
    for rep in hfss.post.all_report_names:
        hfss.post.export_report_to_csv(OUT, rep)

    # Embedded element patterns: excite one port (1 W), terminate the others in 50 ohm,
    # export complex RHCP far field on the hemisphere grid. Phase reference = global origin
    # = array centre, so the geometric phase k*r_i is included (that is what AoA uses).
    pol = "rETotal" if args.model == "linear" else "rERHCP"
    for i, port in enumerate(ports, start=1):
        src = {f"{pp}:1": ("1W" if pp == port else "0W", "0deg") for pp in ports}
        hfss.edit_sources(src)
        data = hfss.post.get_solution_data(
            expressions=[f"re({pol})", f"im({pol})", "dB(GainRHCP)" if pol == "rERHCP" else "dB(GainTotal)"],
            setup_sweep_name="Setup1 : LastAdaptive",
            report_category="Far Fields",
            context="FF_hemi",
            primary_sweep_variable="Theta",
            variations={"Theta": ["All"], "Phi": ["All"], "Freq": [f"{f0_ghz}GHz"]},
        )
        data.export_data_to_csv(os.path.join(OUT, f"{tag}_ff_P{i}.csv"))
    hfss.edit_sources({f"{pp}:1": ("1W", "0deg") for pp in ports})
    step(f"    exported results to {OUT}")

step("[9] FINISHED. AEDT stays open: see Project Manager > Results. Log:", LOG_PATH)
