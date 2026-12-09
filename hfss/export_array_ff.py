"""
Export the embedded-element far fields of an ALREADY SOLVED 2x2 array (no re-solve).

Use when the array was solved by hand (right-click Setup1 > Analyze) and results/hfss/array_ff_P*.csv
are missing. Keep AEDT open with the Beacon_array project, then:

    python hfss\\export_array_ff.py

It connects to the running AEDT, uses the active project and the design 'aoa_array_2x2', and for each
port excites only that port (1 W, others 0 W) and writes re/im of rERHCP on the FF_hemi sphere at f0.
"""
import json
import os

from ansys.aedt.core import Hfss

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "results", "hfss")
os.makedirs(OUT, exist_ok=True)
cfg = json.load(open(os.path.join(ROOT, "project_config.json")))
f0_ghz = cfg["beacon_link"]["freq_center_hz"] / 1e9

print("[1] Connecting to the open AEDT session ...", flush=True)
hfss = Hfss(design="aoa_array_2x2", new_desktop=False, student_version=True)
print("    project:", hfss.project_name, " design:", hfss.design_name, flush=True)

ports = ["P1", "P2", "P3", "P4"]
for i, port in enumerate(ports, start=1):
    print(f"[2.{i}] Exciting {port} only and exporting far field ...", flush=True)
    hfss.edit_sources({f"{p}:1": ("1W" if p == port else "0W", "0deg") for p in ports})
    data = hfss.post.get_solution_data(
        expressions=["re(rERHCP)", "im(rERHCP)", "dB(GainRHCP)"],
        setup_sweep_name="Setup1 : LastAdaptive",
        report_category="Far Fields",
        context="FF_hemi",
        primary_sweep_variable="Theta",
        variations={"Theta": ["All"], "Phi": ["All"], "Freq": [f"{f0_ghz}GHz"]},
    )
    if not data:
        raise SystemExit("No far-field data. Is the array solved, and does Radiation > FF_hemi exist?")
    path = os.path.join(OUT, f"array_ff_P{i}.csv")
    data.export_data_to_csv(path)
    print("    wrote", path, flush=True)

hfss.edit_sources({f"{p}:1": ("1W", "0deg") for p in ports})
hfss.save_project()
print("[3] Done. Now run:  python design\\aoa_from_hfss.py", flush=True)
