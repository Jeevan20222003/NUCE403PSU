"""Fit the 900 K feedback and write the new kinetics/feedback into point_kinetics/pk_inputs.json.
Run on the host after run_hfp900.py (and run_fuel560.py): python fit_hfp900.py <path to pk_inputs.json>"""
import glob
import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.abspath(__file__))
INPUTS = sys.argv[1]
S = json.load(open(os.path.join(ROOT, "summary.json")))
fin = S["final"]
IF97 = {555.0: 0.7610, 565.0: 0.7427, 575.0: 0.7227, 595.0: 0.6753, 610.0: 0.6282, 617.0: 0.5990}

runs = {"base": {"T_fuel": 900.0, "T_water": 565.0, "rho_water": 0.72, "k": fin["k"], "sigma": fin["sigma"]}}
runs.update(S["coefficient_runs"])
for f in glob.glob(os.path.join(ROOT, "fuel_*", "result.json")):          # e.g. the extra 560 K point
    r = json.load(open(f))
    name = os.path.basename(os.path.dirname(f))
    if name not in runs:
        tf, tw, rw = r["T_fuel_water_rho"]
        runs[name] = {"T_fuel": tf, "T_water": tw, "rho_water": rw, "k": r["k"], "sigma": r["sigma"]}


def rho(n):
    k, s = runs[n]["k"], runs[n]["sigma"]
    return 1e5 * (1 - 1 / k), 1e5 * s / k ** 2


r0 = rho("base")[0]
# The base run (the final critical run, which also carried the IFP and pin tallies) sits 60 pcm (3.3 sigma) below the
# fuel fit and 74 pcm (4.0 sigma) below the coolant fit; only reactivity differences enter the PK model, so it is left out of the fits.
EXCL = {"base"}
# fuel: rho = A (sqrt(T) - sqrt(900)) + c
fn = sorted([n for n in runs if n.startswith("fuel_")], key=lambda n: runs[n]["T_fuel"])
Tf = np.array([runs[n]["T_fuel"] for n in fn])
rf = np.array([rho(n)[0] for n in fn])
sf = np.array([rho(n)[1] for n in fn])
X = np.column_stack([np.sqrt(Tf) - np.sqrt(900.0), np.ones(len(fn))])
W = np.diag(1 / sf ** 2)
cov = np.linalg.inv(X.T @ W @ X)
A, c = cov @ X.T @ W @ rf
chi2_f = float(np.sum(((rf - X @ [A, c]) / sf) ** 2))
sA = float(np.sqrt(cov[0, 0]))
alpha_f = A / (2 * np.sqrt(900.0))
print(f"fuel: A = {A:.2f} +/- {sA:.2f} pcm/sqrt(K), chi2 {chi2_f:.2f} ({len(fn) - 2} dof); alpha_f(900 K) = "
      f"{alpha_f:.3f} +/- {abs(alpha_f) * sA / abs(A):.3f} pcm/K; points {Tf.tolist()}")

# coolant: y = IF97 density change from 565 K (= OpenMC density - 0.72); rho = g1 y + g2 y^2 + c
cn = sorted([n for n in runs if n.startswith("cool_")], key=lambda n: runs[n]["T_water"])
Tc = np.array([runs[n]["T_water"] for n in cn])
y = np.array([runs[n]["rho_water"] for n in cn]) - 0.72
rc = np.array([rho(n)[0] for n in cn])
sc = np.array([rho(n)[1] for n in cn])
fits = {}
for deg in (2, 3):
    p, cv = np.polyfit(y, rc, deg, w=1 / sc, cov="unscaled")
    res = rc - np.polyval(p, y)
    fits[deg] = {"g": [float(v) for v in p[:-1][::-1]], "sigma_g": [float(np.sqrt(cv[i, i])) for i in range(deg)][::-1],
                 "chi2": float(np.sum((res / sc) ** 2)), "dof": len(cn) - deg - 1, "residuals_pcm": res.tolist()}
    print(f"coolant poly{deg}: g = {[round(v) for v in fits[deg]['g']]}, chi2 {fits[deg]['chi2']:.2f} "
          f"({fits[deg]['dof']} dof), residuals {np.round(res, 1).tolist()}")
g = fits[2]
(r555, s555), (r575, s575) = rho("cool_555"), rho("cool_575")
a_c, s_ac = (r575 - r555) / 20.0, float(np.hypot(s555, s575)) / 20.0
print(f"coolant central difference at 565 K: {a_c:.2f} +/- {s_ac:.2f} pcm/K; dollar = {1e5 * fin['beta_total'][0] / -a_c:.2f} K")

inp = json.load(open(INPUTS))
k = inp["kinetics"]
k["source"] = (f"IFP tallies, 100,000 particles x 300 batches at the HFP (900 K, 565 K, 0.72 g/cm3) two-bank critical "
               f"state, regulating bank at {S['critical_depth_cm']} cm (openmc-work/hfp900/summary.json)")
k["Lambda_s"], k["Lambda_sigma_s"] = fin["Lambda_s"]
k["beta_i"] = [b[0] for b in fin["beta_groups"]]
k["beta_i_sigma"] = [b[1] for b in fin["beta_groups"]]
fb = inp["feedback"]
fb.update({
    "source": "100,000 particles x 300 batches, one temperature changed at a time, HFP 900 K two-bank critical "
              "state (openmc-work/hfp900)",
    "T_fuel_ref_K": 900.0, "T_cool_ref_K": 565.0, "rho_water_ref_gcc": 0.7427,
    "operating_density_gcc": 0.72,
    "density_note": "OpenMC runs use the report's 0.72 g/cm3 at 565 K and change it by the IAPWS-IF97 density change "
                    "at 15.5 MPa; y = rho_IF97(T_c) - rho_IF97(565 K) is that change",
    "fuel_A_pcm_per_sqrtK": float(A), "fuel_A_sigma": sA, "fuel_valid_K": [float(Tf.min()), float(Tf.max())], "base_point_note": "the base run (k = %.5f) is 60 pcm (3.3 sigma) below the fuel fit and 74 pcm (4.0 sigma) below the coolant fit and is left out of the fits; drho values are relative to it" % fin["k"],
    "cool_g1_pcm_per_gcc": g["g"][0], "cool_g2_pcm_per_gcc2": g["g"][1], "cool_valid_K": [float(Tc.min()), float(Tc.max())],
    "cool_rel_sigma": g["sigma_g"][0] / abs(g["g"][0]),
    "cool_fit_note": f"rho_c = g1 y + g2 y^2 fitted to {len(cn)} OpenMC runs at {Tc.tolist()} K (chi2 = {g['chi2']:.2f}, "
                     f"{g['dof']} dof)",
    "alpha_fuel_linear_pcm_per_K": float(alpha_f), "alpha_fuel_central_sigma": abs(alpha_f) * sA / abs(A),
    "alpha_fuel_note": "slope of the Doppler fit at 900 K (no symmetric pair of runs around 900 K)",
    "alpha_cool_linear_pcm_per_K": float(a_c), "alpha_cool_central_sigma": s_ac,
    "fuel_points": [{"T_fuel_K": runs[n]["T_fuel"], "drho_pcm": round(rho(n)[0] - r0, 2),
                     "sigma_pcm": round(rho(n)[1], 2)} for n in fn],
    "cool_points": [{"T_cool_K": runs[n]["T_water"], "rho_water_gcc": IF97[runs[n]["T_water"]],
                     "openmc_density_gcc": runs[n]["rho_water"], "drho_pcm": round(rho(n)[0] - r0, 2),
                     "sigma_pcm": round(rho(n)[1], 2)} for n in cn],
})
fb.pop("cool_g3_pcm_per_gcc3", None)
inp["plant"]["T_fuel_avg_K"] = 900.0
inp["scenario"]["initial_state"] = (f"HFP critical at 20 MWth (fuel 900 K, water 565 K at 0.72 g/cm3, as in the report), "
                                    f"two-bank control (holding bank {'+'.join(S['holding_bank'])}, regulating bank at "
                                    f"{S['critical_depth_cm']} cm), BOL, xenon-free; coolant 555/575 K")
inp["_about"] = ("Inputs for pk_solver.py and ulohs_analysis.py. Kinetics and feedback come from OpenMC 0.15.3 / "
                 "ENDF/B-VIII.0 runs at the group's HFP state (fuel 900 K, water 565 K, 0.72 g/cm3) with two-bank "
                 f"control (regulating bank at {S['critical_depth_cm']} cm). Plant inputs, scenario and criteria "
                 "were settled on 2026-12-11.")
json.dump(inp, open(INPUTS, "w"), indent=2)
json.dump({"runs": runs, "fuel_fit": {"A": float(A), "sigma_A": sA, "chi2": chi2_f, "alpha_900": float(alpha_f)},
           "cool_fits": fits, "alpha_cool_central": [a_c, s_ac]},
          open(os.path.join(ROOT, "pk_feedback_900.json"), "w"), indent=2)
print("wrote", INPUTS, "and pk_feedback_900.json")
