"""Extra fuel-temperature point at 560 K for the 900 K state (the ULOHS cools the fuel to about 570 K).
Same configuration and statistics as the coefficient runs in run_hfp900.py (run after it, inside the container)."""
import json
import os
import shutil
import sys
import time

sys.path.insert(0, "/repo")
import openmc
import openmc.data
import openmc_microPWR as m

ROOT = "/work/hfp900"
s = json.load(open(os.path.join(ROOT, "summary.json")))
hold, zc = s["holding_bank"], s["critical_depth_cm"]
needed = {"U234", "U235", "U238", "O16", "O17", "O18", "He3", "He4", "Zr90", "Zr91", "Zr92", "Zr94", "Zr96",
          "Sn112", "Sn114", "Sn115", "Sn116", "Sn117", "Sn118", "Sn119", "Sn120", "Sn122", "Sn124",
          "Fe54", "Fe56", "Fe57", "Fe58", "Cr50", "Cr52", "Cr53", "Cr54", "H1", "H2", "B10", "B11",
          "C12", "C13", "c_H_in_H2O"}
lib = openmc.data.DataLibrary.from_xml(os.environ["OPENMC_CROSS_SECTIONS"])
new = openmc.data.DataLibrary()
os.makedirs("/tmp/xs", exist_ok=True)
for e in lib.libraries:
    if set(e["materials"]) & needed:
        dst = os.path.join("/tmp/xs", os.path.basename(e["path"]))
        shutil.copy(e["path"], dst)
        new.register_file(dst)
new.export_to_xml("/tmp/xs/cross_sections.xml")
openmc.config["cross_sections"] = "/tmp/xs/cross_sections.xml"

name = "fuel_560"
d = os.path.join(ROOT, name)
os.makedirs(d, exist_ok=True)
os.chdir(d)
m.STATES[name] = (560.0, 565.0, 0.72)
model = m.build_model(name, "ACO", 13.0, particles=100000, inactive=50, batches=300, depth=zc, hold=hold)
t0 = time.time()
sp = model.run(output=False)
with openmc.StatePoint(sp) as st:
    out = {"state": name, "T_fuel_water_rho": [560.0, 565.0, 0.72], "hold": hold, "depth_cm": zc,
           "particles": 100000, "batches": 300, "k": st.keff.nominal_value, "sigma": st.keff.std_dev,
           "wall_s": round(time.time() - t0)}
json.dump(out, open(os.path.join(d, "result.json"), "w"), indent=2)
with open(os.path.join(ROOT, "progress.log"), "a") as f:
    f.write(time.strftime("%H:%M:%S ") + f"{name:28s} k = {out['k']:.5f} +/- {out['sigma']:.5f} ({out['wall_s']} s)\n")
print(out)
