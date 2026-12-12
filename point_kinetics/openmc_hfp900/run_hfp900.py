"""Point-kinetics inputs at the group's hot full power state: fuel 900 K, water 565 K, 0.72 g/cm3
(run inside openmc/openmc:v0.15.3, with the repo's openmc_microPWR.py where STATES["HFP"] = (900, 565, 0.72)).

A. check: HFP rods out reproduces the report's k = 1.39218 +/- 0.00046 (20,000 x 250)
B. holding bank: the 16-rod pattern off63+diag3+axis3 (the 650 K choice), fewer rods only if it leaves k < 1.003
C. regulating-bank critical depth (20,000 x 250 search runs, PCHIP on rho(depth))
D. final run at the critical depth, 100,000 x 300 (50 inactive): IFP kinetics (6 groups), pin powers
   (85 x 85 pin mesh, 85 x 85 x 20 pin mesh, 5 x 5 x 60 assembly mesh)
E. operating-point coefficients at the critical depth, 100,000 x 300, one temperature changed at a time:
   fuel 600 / 750 / 1000 K (water 565 K, 0.72 g/cm3);
   coolant 555 / 575 / 595 / 610 / 617 K with density 0.72 + [rho_IF97(T) - rho_IF97(565 K)] (fuel 900 K):
   the report's 0.72 g/cm3 at 565 K, changed by the real IAPWS-IF97 density changes at 15.5 MPa.
The final run D is the base point of the coefficients.
"""
import json
import os
import shutil
import sys
import time

import numpy as np
from scipy.interpolate import PchipInterpolator

sys.path.insert(0, "/repo")
import openmc
import openmc.data
import openmc_microPWR as m

ROOT = "/work/hfp900"
LOG = os.path.join(ROOT, "progress.log")
ENR = 13.0
K_ACI = (0.85035, 0.00047)      # report Table 4, HFP all rods in (900 K, 0.72), identical geometry
assert m.STATES["HFP"] == (900.0, 565.0, 0.72), m.STATES["HFP"]


def log(msg):
    line = time.strftime("%H:%M:%S ") + msg
    print(line, flush=True)
    with open(LOG, "a") as f:
        f.write(line + "\n")


needed = {"U234", "U235", "U238", "O16", "O17", "O18", "He3", "He4", "Zr90", "Zr91", "Zr92", "Zr94", "Zr96",
          "Sn112", "Sn114", "Sn115", "Sn116", "Sn117", "Sn118", "Sn119", "Sn120", "Sn122", "Sn124",
          "Fe54", "Fe56", "Fe57", "Fe58", "Cr50", "Cr52", "Cr53", "Cr54", "H1", "H2", "B10", "B11",
          "C12", "C13", "c_H_in_H2O"}
try:
    lib = openmc.data.DataLibrary.from_xml(os.environ["OPENMC_CROSS_SECTIONS"])
    new = openmc.data.DataLibrary()
    os.makedirs("/tmp/xs", exist_ok=True)
    for e in lib.libraries:
        if set(e["materials"]) & needed:
            dst = os.path.join("/tmp/xs", os.path.basename(e["path"]))
            shutil.copy(e["path"], dst)
            new.register_file(dst)
    new.export_to_xml("/tmp/xs/cross_sections.xml")
    os.environ["OPENMC_CROSS_SECTIONS"] = "/tmp/xs/cross_sections.xml"
    openmc.config["cross_sections"] = "/tmp/xs/cross_sections.xml"
except Exception as exc:
    log(f"local cross-section copy failed ({exc}); using the mounted library")

half = 2.5 * m.A_PITCH
NP = 5 * m.N


def mesh(nx, nz):
    msh = openmc.RegularMesh()
    msh.lower_left = (-half, -half, -m.H_ACT / 2)
    msh.upper_right = (half, half, m.H_ACT / 2)
    msh.dimension = (nx, nx, nz)
    return msh


def run(name, state="HFP", hold=None, depth=None, rods="ACO", particles=20000, batches=250, final=False):
    d = os.path.join(ROOT, name)
    f = os.path.join(d, "result.json")
    if os.path.exists(f):
        return json.load(open(f))
    os.makedirs(d, exist_ok=True)
    os.chdir(d)
    model = m.build_model(state, rods, ENR, particles=particles, inactive=50, batches=batches, depth=depth, hold=hold)
    if final:
        model.settings.ifp_n_generation = 10
        model.add_kinetics_parameters_tallies(num_groups=6)
        for tname, nx, nz in (("pin 2d", NP, 1), ("pin 3d", NP, 20), ("asm 3d", 5, 60)):
            t = openmc.Tally(name=tname)
            t.filters = [openmc.MeshFilter(mesh(nx, nz))]
            t.scores = ["kappa-fission"]
            model.tallies.append(t)
    t0 = time.time()
    sp = model.run(output=False)
    out = {"state": state, "T_fuel_water_rho": list(m.STATES[state]), "hold": hold, "depth_cm": depth,
           "particles": particles, "batches": batches}
    with openmc.StatePoint(sp) as s:
        out["k"], out["sigma"] = s.keff.nominal_value, s.keff.std_dev
        if final:
            gt, beta = s.get_kinetics_parameters()
            out["Lambda_s"] = [gt.nominal_value, gt.std_dev]
            out["beta_groups"] = [[b.nominal_value, b.std_dev] for b in beta]
            tot = sum(beta)
            out["beta_total"] = [tot.nominal_value, tot.std_dev]
            p2, p3, pa = (s.get_tally(name=n) for n in ("pin 2d", "pin 3d", "asm 3d"))
            np.savez(os.path.join(d, "pin_power.npz"),
                     pin2=p2.mean.reshape(NP, NP), pin2_sd=p2.std_dev.reshape(NP, NP),
                     pin3=p3.mean.reshape(20, NP, NP), pin3_sd=p3.std_dev.reshape(20, NP, NP),
                     asm3=pa.mean.reshape(60, 5, 5), asm3_sd=pa.std_dev.reshape(60, 5, 5))
    out["wall_s"] = round(time.time() - t0)
    json.dump(out, open(f, "w"), indent=2)
    log(f"{name:28s} k = {out['k']:.5f} +/- {out['sigma']:.5f} ({out['wall_s']} s)")
    return out


# A. reproduce the report's HFP rods-out k
chk = run("check_HFP_ACO")
log(f"check: HFP ACO {chk['k']:.5f} vs report 1.39218 +/- 0.00046 "
    f"({(chk['k'] - 1.39218) / np.hypot(chk['sigma'], 0.00046):+.1f} sigma)")

# B. holding bank
PATTERNS = [["off63", "diag3", "axis3"], ["off63", "diag3", "center"], ["off63", "diag3"]]
for hold in PATTERNS:
    scr = run("screen_" + "+".join(hold), hold=hold, depth=0.0)
    if scr["k"] - 2 * scr["sigma"] > 1.003:
        break
log(f"holding bank {'+'.join(hold)}: k with regulating bank out = {scr['k']:.5f}")

# C. critical depth
pts = {0.0: (scr["k"], scr["sigma"]), m.H_ACT: K_ACI}


def crit(points):
    z = np.array(sorted(points))
    rho = np.array([1 - 1 / points[v][0] for v in z])
    f = PchipInterpolator(z, rho)
    zz = np.linspace(z[0], z[-1], 24001)
    return float(zz[np.argmin(np.abs(f(zz)))])


for zz in (25.0, 50.0):
    r = run(f"search_{zz:06.2f}", hold=hold, depth=zz)
    pts[zz] = (r["k"], r["sigma"])
for _ in range(2):
    zc = round(crit(pts), 2)
    if zc in pts:
        break
    r = run(f"search_{zc:06.2f}", hold=hold, depth=zc)
    pts[zc] = (r["k"], r["sigma"])
zc = round(crit(pts), 2)
log(f"critical regulating-bank depth {zc} cm")

# D. final run: kinetics + pin powers (also the coefficients' base point)
fin = run("final_critical", hold=hold, depth=zc, particles=100000, batches=300, final=True)
log(f"final: k {fin['k']:.5f}; beta_eff {1e5 * fin['beta_total'][0]:.0f} +/- {1e5 * fin['beta_total'][1]:.0f} pcm; "
    f"Lambda {fin['Lambda_s'][0] * 1e6:.2f} us")

# E. coefficients
RHO_IF97 = {555.0: 0.7610, 565.0: 0.7427, 575.0: 0.7227, 595.0: 0.6753, 610.0: 0.6282, 617.0: 0.5990}
coef = {"base": {"T_fuel": 900.0, "T_water": 565.0, "rho_water": 0.72, "k": fin["k"], "sigma": fin["sigma"]}}
for tf in (600.0, 750.0, 1000.0):
    name = f"fuel_{tf:.0f}"
    m.STATES[name] = (tf, 565.0, 0.72)
    r = run(name, state=name, hold=hold, depth=zc, particles=100000, batches=300)
    coef[name] = {"T_fuel": tf, "T_water": 565.0, "rho_water": 0.72, "k": r["k"], "sigma": r["sigma"]}
for tw in (555.0, 575.0, 595.0, 610.0, 617.0):
    name = f"cool_{tw:.0f}"
    rho_w = round(0.72 + RHO_IF97[tw] - RHO_IF97[565.0], 4)
    m.STATES[name] = (900.0, tw, rho_w)
    r = run(name, state=name, hold=hold, depth=zc, particles=100000, batches=300)
    coef[name] = {"T_fuel": 900.0, "T_water": tw, "rho_water": rho_w, "k": r["k"], "sigma": r["sigma"]}
summary = {"state": "HFP fuel 900 K, water 565 K, 0.72 g/cm3", "check_HFP_ACO": chk, "holding_bank": hold,
           "screen_k": [scr["k"], scr["sigma"]], "search_points": {str(k): v for k, v in sorted(pts.items())},
           "critical_depth_cm": zc, "final": {k: v for k, v in fin.items()}, "coefficient_runs": coef}
json.dump(summary, open(os.path.join(ROOT, "summary.json"), "w"), indent=2)
log("ALL DONE")
