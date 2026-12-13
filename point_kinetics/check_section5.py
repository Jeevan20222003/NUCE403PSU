"""Check every number in section5_draft.md against the repo files it comes from.

Each check recomputes a value from its source, formats it the way the draft writes it, and confirms that
text appears in the draft. A few narrative values (coolant rise in the first minute, reactivity at 60 s,
inlet temperature at 300 s) come from a rerun of the baseline with pk_solver's dense output.
    python check_section5.py
"""
import csv
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import pk_solver as pk  # noqa: E402

import re  # noqa: E402
draft = open(os.path.join(HERE, "section5_draft.md"), encoding="utf-8").read()
draft = re.sub(r"<sub>(.*?)</sub>", r"_\1", re.sub(r"<sup>(.*?)</sup>", r"^\1", draft))   # x<sub>i</sub> -> x_i, x<sup>n</sup> -> x^n
inp = json.load(open(os.path.join(HERE, "pk_inputs.json")))
kin, fb, pl, hcin = inp["kinetics"], inp["feedback"], inp["plant"], inp["hot_channel"]
crit = json.load(open(os.path.join(HERE, "openmc_hfp900", "critical_state.json")))
an = json.load(open(os.path.join(HERE, "results", "ulohs_analysis.json")))
ver = json.load(open(os.path.join(HERE, "results", "verification.json")))
san = json.load(open(os.path.join(HERE, "results", "sanity_checks.json")))
base = an["cases"]["base"]
bm, bp = base["metrics"], base["plant"]
hc = an["hot_channel_baseline"]["hot_channel"]


def tend(case):                       # final primary-water temperature (K)
    return an["cases"][case]["metrics"]["T_primary_end_K"]


def tsat_h(case):                     # time for the core outlet to reach saturation (h)
    return an["cases"][case]["metrics"]["t_sat_core_outlet_s"] / 3600


def pm(v, s, nd):
    return f"{v:.{nd}f} ± {s:.{nd}f}"


def signed(v):
    s = f"{abs(v):,.0f}"
    return ("+" if v > 0 else "−") + s


checks = []


def add(label, text):
    checks.append((label, text, text in draft))


# 5.1
add("flow", f"{bp['core_flow_kg_s']:.1f} kg/s")
add("T_sat", f"T_sat = {bp['T_sat_K']:.2f} K")
add("melting limit", f"{inp['criteria'][1]['limit_K']:.0f} K, the melting point of UO_2")
# 5.2
add("critical depth", f"{crit['regulating_bank_depth_cm']:.2f} cm from the top")
add("k critical", "k_eff = " + pm(crit["k_critical"][0], crit["k_critical"][1], 5))
add("holding worth", f"{crit['holding_bank_worth_pcm']:,} pcm")
add("regulating worth", f"{crit['regulating_bank_worth_pcm']:,} pcm")
add("differential worth", f"about {crit['regulating_bank_differential_worth_pcm_per_cm_25_to_50cm']:.0f} pcm/cm")
for i, (b, s, lam) in enumerate(zip(kin["beta_i"], kin["beta_i_sigma"], kin["lambda_i_per_s"]), 1):
    add(f"beta_{i}", f"| {i} | {pm(1e5 * b, 1e5 * s, 1)} | {float(f'{lam:.4g}'):g} |")
add("beta_eff", "β_eff = " + pm(1e5 * sum(kin["beta_i"]), 1e5 * crit["beta_eff"][1], 0) + " pcm")
add("Lambda", "Λ = " + pm(1e6 * kin["Lambda_s"], 1e6 * kin["Lambda_sigma_s"], 2) + " μs")
# 5.3
for p in fb["fuel_points"]:
    add(f"fuel {p['T_fuel_K']:.0f} K", f"| Fuel | {p['T_fuel_K']:.0f} | 0.72 | {signed(p['drho_pcm'])} ± {p['sigma_pcm']:.0f} |")
for p in fb["cool_points"]:
    add(f"coolant {p['T_cool_K']:.0f} K", f"| Coolant | {p['T_cool_K']:.0f} | {p['openmc_density_gcc']:.4f} | "
        f"{signed(p['drho_pcm'])} ± {p['sigma_pcm']:.0f} |")
add("Doppler A", f"A = −{abs(fb['fuel_A_pcm_per_sqrtK']):.1f} ± {fb['fuel_A_sigma']:.1f} pcm K^−½")
add("alpha_f", "α_f = −" + pm(abs(fb["alpha_fuel_linear_pcm_per_K"]), fb["alpha_fuel_central_sigma"], 2) + " pcm/K")
add("g1", f"g_1 = {fb['cool_g1_pcm_per_gcc']:,.0f}")
add("g2", f"g_2 = −{abs(round(fb['cool_g2_pcm_per_gcc2'], -1)):,.0f}")
add("alpha_c", "α_c = −" + pm(abs(fb["alpha_cool_linear_pcm_per_K"]), fb["alpha_cool_central_sigma"], 1) + " pcm/K")
add("fit ranges", f"between {fb['fuel_valid_K'][0]:.0f} and {fb['fuel_valid_K'][1]:.0f} K for the fuel and between "
    f"{fb['cool_valid_K'][0]:.0f} and {fb['cool_valid_K'][1]:.0f} K for the coolant")
# offsets of the two fits from the critical run, recomputed from the raw OpenMC k values
def _rho(k):
    return 1e5 * (1 - 1 / k)


_runs = {d: json.load(open(os.path.join(HERE, "openmc_hfp900", d, "result.json")))
         for d in os.listdir(os.path.join(HERE, "openmc_hfp900")) if d.startswith(("fuel_", "cool_", "final_critical"))}
_b = _runs["final_critical"]
_r0, _s0 = _rho(_b["k"]), 1e5 * _b["sigma"] / _b["k"] ** 2
_f = sorted((v["T_fuel_water_rho"][0], v) for d, v in _runs.items() if d.startswith("fuel_"))
_X = np.column_stack([np.sqrt([t for t, _ in _f]) - 30.0, np.ones(len(_f))])
_w = np.diag([(_b2["k"] ** 2 / (1e5 * _b2["sigma"])) ** 2 for _, _b2 in _f])
_cf = (np.linalg.inv(_X.T @ _w @ _X) @ _X.T @ _w @ np.array([_rho(v["k"]) for _, v in _f]))[1]
_c = sorted((v["T_fuel_water_rho"][2], v) for d, v in _runs.items() if d.startswith("cool_"))
_y = np.array([d - 0.72 for d, _ in _c])
_X = np.column_stack([_y, _y ** 2, np.ones(len(_c))])
_w = np.diag([(_b2["k"] ** 2 / (1e5 * _b2["sigma"])) ** 2 for _, _b2 in _c])
_cc = (np.linalg.inv(_X.T @ _w @ _X) @ _X.T @ _w @ np.array([_rho(v["k"]) for _, v in _c]))[2]
add("critical-run offsets", f"sat {_cf - _r0:.0f} pcm ({(_cf - _r0) / _s0:.1f}σ) below the fuel fit and "
    f"{_cc - _r0:.0f} pcm ({(_cc - _r0) / _s0:.1f}σ) below the coolant fit")
add("critical-run sigma", f"adds a common ±{_s0:.0f} pcm")
rho_slope = -(pk.water(565.5, 15.5)[0] - pk.water(564.5, 15.5)[0])
chord = (998 - 720) / 271.4
add("density slope", f"{rho_slope:.2f} kg/m^3 per kelvin")
add("chord slope", f"{chord:.2f} kg/m^3 per kelvin")
add("slope ratio", f"about {rho_slope / chord:.1f} times")
add("worth per density", f"worth {fb['cool_g1_pcm_per_gcc'] / 1000:.0f} pcm at the critical state but {4067 / 278:.1f} pcm")
add("ratio 6.2", f"{abs(fb['alpha_cool_linear_pcm_per_K']) / 14.99:.1f} times larger")
add("dollar in K", f"about {1e5 * sum(kin['beta_i']) / abs(fb['alpha_cool_linear_pcm_per_K']):.1f} K of coolant")
# 5.4
add("source", f"S_n = {kin['source_n_per_s'] / 1e4:.1f} × 10^4 n/s")
add("energy per fission", f"E_f = {kin['energy_per_fission_MeV']:.0f} MeV per fission")
add("nu", f"ν = {kin['nu_bar']} neutrons per fission")
add("M_f", f"M_f = {bp['M_fuel_kg']:,.0f} kg")
add("M_c", f"M_c = {bp['M_core_coolant_kg']:.0f} kg")
add("M_L", f"M_L = {bp['M_loop_kg']:,.0f} kg")
add("R_f", f"R_f = {bp['R_f_K_per_MW']:.2f} K/MW")
add("tau_f", f"fuel time constant is {bp['fuel_time_constant_s']:.1f} s")
add("transits", f"core transit time {bp['core_transit_s']:.1f} s and the loop transit time {bp['loop_transit_s']:.0f} s")
add("no decay heat", "decay heat is not included" if bp["decay_heat"] == "not modeled" else "CHECK")
add("verification count", f"passes {len(ver)} automated checks" if all(v["pass"] for v in ver) else "FAIL")
add("sanity count", f"and {len(san)} hand checks" if all(v["pass"] for v in san) else "FAIL")
per = [v["detail"] for v in ver if v["check"].startswith("asymptotic period")]
add("inhour +0.3", "+$0.3 (13.36 s)" if "13.36" in per[0] else "MISSING")
add("inhour +0.8", "+$0.8 (0.72 s)" if "0.72" in per[1] else "MISSING")
eb = max(abs(v["error"]) for v in ver if v["check"].startswith("energy balance"))
add("energy balance", "energy conservation to 10^−13" if eb < 1e-13 else "MISSING")
s1 = next(v for v in san if v["check"].startswith("1b."))
add("hand final temperature", "to within 0.001 K" if abs(s1["error"]) < 1e-3 else "CHECK")

# baseline rerun for narrative values
m = pk.ulohs(pk.Model())
r = m.run(20000.0)
s60 = m.at(r, 60.0)
add("coolant rise 1 min", f"about {s60['T_c'] - bp['T_c0_K']:.0f} K in the first minute")
add("coolant ρ at 60 s", f"inserts −${abs(m.rho_cool(s60['T_c']) - m.rho_cool(m.Tc0)) / m.beta:.2f}")
add("Doppler ρ at 60 s", f"gives back +${(m.rho_fuel(s60['T_f']) - m.rho_fuel(m.Tf0)) / m.beta:.2f}")
add("net ρ at 60 s", f"net reactivity at 60 s is −${abs(s60['rho']) / m.beta:.2f}")
add("fission at 60 s", f"{bm['P_fission_60s_pct']:.1f}% of P_0 at 60 s")
add("fission < 1%", f"below 1% at {bm['t_fission_below_1pct_s']:.0f} s")
ef = [v["value"] for v in san if v["check"].startswith("9.")]
add("e-folding", f"every {ef[0]:.0f}–{ef[1]:.0f} s, close to the limit 1/λ_1 = {1 / kin['lambda_i_per_s'][0]:.1f} s"
    if min(ef) >= 1 / kin["lambda_i_per_s"][0] else "CHECK")
add("Doppler at end", f"Doppler feedback becomes positive (+${bm['rho_fuel_end_dollars']:.2f})")
add("coolant at end", f"coolant feedback alone (−${abs(bm['rho_cool_end_dollars']):.2f})")
add("net at end", f"holds the reactor ${abs(bm['rho_end_dollars']):.2f} subcritical")
add("rho never > 0", "never rises above zero" if bm["max_reactivity_after_t0_pcm"] <= 0 else "CHECK")
t6 = bm["t_precursors_below_1e-6_s"]
add("precursors < 1e-6", f"within about {round(t6 / 60, -1):.0f} min" if 15 * 60 < t6 < 25 * 60 else f"CHECK ({t6:.0f} s)")
v600 = m.at(r, 600.0)
settled = max(abs(v600[k] - bm["T_primary_end_K"]) for k in ("T_f", "T_c", "T_in")) < 0.1
add("end state", f"settle at a common {bm['T_primary_end_K']:.1f} K within about 10 min" if settled else "CHECK")
add("end margin", f"{bm['margin_to_T_sat_end_K']:.0f} K below saturation. The 10 t")
E_fis = bm["net_heat_to_primary_after_t0_full_power_s"] * bp["P0_MW"]            # MJ (no pump heat in the baseline)
from scipy.integrate import quad  # noqa: E402
E_fuel = bp["M_fuel_kg"] * quad(pk.cp_uo2, bm["T_primary_end_K"], bp["T_f0_K"])[0] / 1e6
add("fuel stored heat", f"absorbed the {E_fuel:.0f} MJ stored in the fuel")
add("fission energy", f"and the {E_fis:.0f} MJ of fission heat")
add("full-power seconds", f"as much as {bm['net_heat_to_primary_after_t0_full_power_s']:.0f} s at full power")
s300 = m.at(r, 300.0)
add("bottom heats", f"555 K → about {s300['T_in']:.0f} K")
add("C3 row", f"Hot-channel outlet {bm['T_out_hot_max_K']:.1f} K at t = 0, its highest value; all temperatures then "
    f"settle at {bm['T_primary_end_K']:.1f} K" if bm["t_T_out_hot_max_s"] == 0.0 else "CHECK")
add("C3 margin", f"Pass ({bm['margin_to_T_sat_min_K']:.1f} K margin)")
# hot channel
add("F_dH", f"F_ΔH = {hcin['F_dH']:.2f}")
add("F_dH symmetric", f"is {hcin['F_dH_symmetric_mean']:.2f} ± {hcin['F_dH_symmetric_sigma']:.2f}")
add("F_Q", f"F_Q = {hcin['F_Q_product']:.2f}")
add("peak linear power", f"peaks at {hc['peak_q1_W_cm']:.0f} W/cm")
add("hot outlet", f"hot-channel outlet is {hc['T_outlet_K']:.1f} K")
add("hot margin", f"{hc['margin_to_T_sat_K']:.1f} K below saturation")
add("centerline", f"peaks at {hc['peak_centerline_K']:.0f} K at z = −{abs(hc['peak_centerline_z_cm']):.0f} cm")
add("margin to melting", f"Pass ({inp['criteria'][1]['limit_K'] - hc['peak_centerline_K']:.0f} K margin)")
add("nucleate boiling", f"between z = −{abs(hc['nucleate_boiling_z_cm'][0]):.0f} and +{hc['nucleate_boiling_z_cm'][1]:.0f} cm")
add("fresh gap", f"would give {an['cases']['fuel654']['plant']['T_f0_K']:.0f} K")
opt40 = an["hot_channel_options"]["40 K (545/585 K, first choice)"]["hot_channel"]["T_outlet_K"]
add("545/585 option", f"at {opt40:.0f} K, above saturation")
axial = np.array(hcin["core_axial_shape"])
z = -60 + 1 + 2 * np.argmax(axial[1:-1]) + 2          # 2 cm nodes, skipping the reflector-interface nodes
add("axial peak", f"z = −{abs(z):.0f} cm, below the regulating bank" if z < 0 else "CHECK")
# 5.6
add("base end", f"| Baseline, 10 t of primary water | {tend('base'):.1f} |")
add("2 t", f"| 2 t | {tend('inv2'):.1f} |")
add("5 t", f"| 5 t | {tend('inv5'):.1f} |")
add("20 t", f"| 20 t | {tend('inv20'):.1f} |")
add("pump heat", f"after {tsat_h('pump50'):.1f} h / {tsat_h('pump100'):.1f} h |")
add("pump heat text", f"after {tsat_h('pump100'):.0f} to {tsat_h('pump50'):.0f} h")
add("ramp 30 s", f"instantly | {tend('ramp30'):.1f} |")
add("linear", f"Eq. (9) | {tend('linear'):.1f} |")
d1s = max(abs(tend(cs) - tend("base")) for cs in ("beta_p", "beta_m", "lam_p", "lam_m", "fuel_p", "fuel_m", "cool_p", "cool_m"))
add("±1σ", f"within {d1s:.2f} K of the baseline")
mins = [an["cases"][c]["metrics"]["margin_to_T_sat_min_K"] for c in an["cases"] if not c.startswith(("pump", "dT40"))]
add("smallest margin", f"smallest margin, {min(mins):.1f} K, in the hot channel")
add("2 t hotter", f"end state is {tend('inv2') - tend('base'):.0f} K hotter but still "
    f"{an['cases']['inv2']['metrics']['margin_to_T_sat_end_K']:.0f} K below saturation")

sys.stdout.reconfigure(encoding="utf-8")
bad = [c for c in checks if not c[2]]
for label, text, ok in checks:
    print(f"{'ok  ' if ok else 'FAIL'} {label:<22} {text}")
print(f"\n{len(checks) - len(bad)} of {len(checks)} draft numbers match their sources")
sys.exit(1 if bad else 0)
