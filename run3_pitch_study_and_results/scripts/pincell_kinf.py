"""Infinite pin-cell k_inf vs pitch (moderation effect only, no leakage).

Same pin, materials and temperatures as openmc_microPWR.py; reflective boundaries on all sides.
Writes pitch_sweep/pincell/kinf.json.
Usage: python pincell_kinf.py [--threads N]
"""
import argparse, json, os
import numpy as np
import openmc, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
from openmc_microPWR import make_fuel, STATES

PITCHES = [0.98, 1.00, 1.05, 1.10, 1.15, 1.20, 1.26, 1.35, 1.45, 1.55, 1.65, 1.80,
           1.95, 2.10, 2.30, 2.50]
ENR = 13.0
OUT = "pitch_sweep/pincell"


def pincell(state, pitch):
    T_fuel, T_mod, rho_w = STATES[state]
    fuel = make_fuel(ENR, T_fuel)
    gap = openmc.Material(); gap.add_element("He", 1.0); gap.set_density("g/cm3", 0.001)
    gap.temperature = T_fuel
    clad = openmc.Material()
    for el, w in [("Zr", 0.9823), ("Sn", 0.0145), ("Fe", 0.0021), ("Cr", 0.0011)]:
        clad.add_element(el, w, "wo")
    clad.set_density("g/cm3", 6.56); clad.temperature = T_mod
    water = openmc.Material(); water.add_element("H", 2.0); water.add_element("O", 1.0)
    water.set_density("g/cm3", rho_w); water.add_s_alpha_beta("c_H_in_H2O")
    water.temperature = T_mod

    f_or, c_ir, c_or = (openmc.ZCylinder(r=r) for r in (0.4096, 0.4180, 0.4750))
    box = openmc.model.RectangularPrism(pitch, pitch, boundary_type="reflective")
    zlo = openmc.ZPlane(z0=-1, boundary_type="reflective")
    zhi = openmc.ZPlane(z0=1, boundary_type="reflective")
    ax = +zlo & -zhi
    geom = openmc.Geometry([
        openmc.Cell(fill=fuel, region=-f_or & ax),
        openmc.Cell(fill=gap, region=+f_or & -c_ir & ax),
        openmc.Cell(fill=clad, region=+c_ir & -c_or & ax),
        openmc.Cell(fill=water, region=+c_or & -box & ax),
    ])
    s = openmc.Settings()
    s.particles, s.batches, s.inactive = 20000, 150, 30
    s.temperature = {"method": "interpolation"}
    s.source = openmc.IndependentSource(space=openmc.stats.Point())
    s.output = {"tallies": False}
    return openmc.Model(geom, openmc.Materials([fuel, gap, clad, water]), s)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--threads", type=int, default=None)
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    path = f"{OUT}/kinf.json"
    res = json.load(open(path)) if os.path.exists(path) else []
    done = {(r["state"], r["pitch"]) for r in res}
    for state in ["CZP", "HFP"]:
        for p in PITCHES:
            if (state, p) in done:
                continue
            d = f"{OUT}/{state}_p{p:.2f}"
            sp = pincell(state, p).run(cwd=d, threads=a.threads, output=False)
            with openmc.StatePoint(sp) as st:
                res.append({"state": state, "pitch": p, "k": st.keff.n, "sigma": st.keff.s})
            json.dump(res, open(path, "w"), indent=1)
            print(state, p, f"{res[-1]['k']:.5f}", flush=True)
