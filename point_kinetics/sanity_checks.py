"""Sanity checks on the ULOHS analysis: independent hand calculations, consistency with the OpenMC data,
numerical convergence and statistical quality. Complements verify_pk.py, which tests the numerics against exact
solutions. Prints PASS/FAIL per check and writes results/sanity_checks.json.

 1. end state (baseline, 10 t): every node at one temperature, and that temperature from a hand energy balance
 2. time to saturation at constant full power (no feedback) from an energy balance
 3. energy conservation over the whole baseline transient
 4. hot-channel outlet from a direct enthalpy integral (independent of the axial march)
 5. hot-spot centerline from a constant-property hand calculation
 6. feedback slopes at the operating point vs the OpenMC central differences
 7. fitted coolant feedback vs every OpenMC point, and leave-one-out prediction of each point
 8. late-time power decay vs the inhour root at the instantaneous reactivity plus the prompt-jump term
 9. fission power after shutdown falls no faster than the longest-lived precursor group allows (1/lambda_1)
10. precursor groups decay in order of their decay constants
11. solver tolerance convergence (rtol 1e-8 vs 1e-10 with a 5 s step cap)
12. hot-channel axial (30/60/120 nodes) and radial (21/81 rings) discretization
13. sensitivity of the peak centerline to statistical noise in the axial shape (3-node smoothing)
14. heat-sink recovery: time to criticality from the cooling rate and the zero-power critical temperature
15. heat-sink recovery: the core settles back at the original operating point (the only critical state at P0)
16. heat-sink recovery: energy conservation through the restart of heat removal
"""
import json
import os

import numpy as np
from scipy.integrate import quad, trapezoid
from scipy.optimize import brentq

import hot_channel as hc
import pk_solver as pk

INP = json.load(open(pk.INPUTS))
FB = INP["feedback"]
checks = []


def check(name, value, ref, tol, kind="abs", detail=""):
    err = value - ref if kind == "abs" else (value - ref) / ref
    ok = bool(abs(err) <= tol)
    checks.append({"check": name, "value": float(value), "reference": float(ref), "error": float(err),
                   "tolerance": tol, "kind": kind, "pass": ok, "detail": detail})
    unit = "" if kind == "abs" else " (rel.)"
    print(f"{'PASS' if ok else 'FAIL'}  {name:62s} {value:12.5g} vs {ref:12.5g}  err {err:+.3g}{unit} "
          f"(tol {tol:g}) {detail}")


def cp_w(T, p=15.5):
    return pk.water(T, p)[1]


def dH_w(T0, T1, p=15.5):                       # J/kg
    return quad(cp_w, T0, T1, args=(p,))[0]


def dH_f(T0, T1):                               # J/kg
    return quad(pk.cp_uo2, T0, T1)[0]


base = pk.ulohs(pk.Model())
rb = base.run(12 * 3600.0)
t, m = rb["t"], base
lam_1 = m.lam[0]

# 1. end state: with no heat source and no sink once fission stops, the fuel, the core coolant and the loop end at
#    one temperature T_end, where the water has absorbed the fuel's stored heat above T_end plus the fission energy
#    released after t = 0 (here integrated from the power history, independently of the solver's energy accumulator)
ends = [rb[k][-1] for k in ("T_f", "T_c", "T_in")]
check("1a. end state: fuel, core coolant and loop at one temperature (spread, K)", max(ends) - min(ends), 0.0, 0.01)
tg = np.concatenate([[0.0], np.logspace(-3, np.log10(t[-1]), 4000)])
E_fis = m.P0 * trapezoid([m.at(rb, x)["p"] for x in tg], tg)
T_hand = brentq(lambda T: m.Mcc * dH_w(m.Tc0, T) + m.ML * dH_w(m.Tin0, T) - m.Mf * dH_f(T, m.Tf0) - E_fis,
                m.Tin0, m.Tf0)
check("1b. end temperature from a hand energy balance (K)", rb["T_c"][-1], T_hand, 0.05,
      detail=f"(fission energy after t = 0: {E_fis / 1e6:.0f} MJ = {E_fis / m.P0:.1f} s at full power)")

# 2. constant full power, no feedback: P0 t_sat = enthalpy gained, quasi-steady temperatures at the end
mn = pk.ulohs(pk.Model(feedback="none"))
rn = mn.run(3600.0)
dT_core = mn.P0 / (mn.W * cp_w(mn.Tsat - 5.0))  # core rise at the end (c_p near the outlet)
Tc_end, Tin_end = mn.Tsat - dT_core / 2, mn.Tsat - dT_core
Tf_end = Tc_end + mn.Rf * mn.P0
E2 = (mn.Mf * dH_f(mn.Tf0, Tf_end) + mn.Mcc * dH_w(mn.Tc0, Tc_end) + mn.ML * dH_w(mn.Tin0, Tin_end))
check("2. time to saturation at constant power, no feedback (s)", rn["t_saturation"], E2 / mn.P0, 0.03, "rel",
      "(quasi-steady end state; the loop lags the core slightly)")

# 3. energy conservation over the full baseline run
stored = (m.Mf * dH_f(rb["T_f"][0], rb["T_f"][-1]) + m.Mcc * dH_w(rb["T_c"][0], rb["T_c"][-1])
          + m.ML * dH_w(rb["T_in"][0], rb["T_in"][-1]))
check("3. energy balance over the whole baseline transient (rel.)", rb["e_net_s"][-1] * m.P0, stored, 1e-5, "rel",
      f"({stored / 1e9:.3f} GJ)")

# 4. hot-channel outlet by a direct enthalpy integral
res = hc.run_check(INP)
GS = res["inputs"]["gap_scale"]              # gap calibrated to the plant's average fuel T
pin = hc.Pin(INP, GS)
G = m.W / (INP["plant"]["core_flow_area_cm2"] / 1e4)
w = G * pin.A_cell
q_hot = INP["hot_channel"]["F_dH"] * m.P0 / pin.n_pins
T_hot = brentq(lambda T: w * dH_w(m.Tin0, T) - q_hot, m.Tin0, 640.0)
check("4. hot-channel outlet, direct enthalpy integral (K)", res["hot_channel"]["T_outlet_K"], T_hot, 0.05,
      detail=f"(subchannel flow {w * 1e3:.2f} g/s, hot-pin power {q_hot / 1e3:.2f} kW)")

# 5. hot-spot centerline with constant properties at mean temperatures
nodes = res["hot_nodes"]
n_hot = max(nodes, key=lambda n: n["T_centerline"])
q1 = n_hot["q1_W_cm"] * 100.0
T_w = n_hot["T_wall"]
T_ci = T_w + q1 * np.log(pin.rco / pin.rci) / (2 * np.pi * hc.k_zry(T_w + 8.0))
T_s = T_ci + 100.0
for _ in range(50):                               # helium conductivity at the gap's mean temperature
    T_s = T_ci + q1 * GS / (2 * np.pi * 0.5 * (pin.rf + pin.rci) * hc.k_he(0.5 * (T_ci + T_s)) / (pin.rci - pin.rf))
T_cl = T_s + 250.0
for _ in range(50):
    T_cl = T_s + q1 / (4 * np.pi * hc.k_uo2(0.5 * (T_s + T_cl)))
check("5. hot-spot centerline, constant-property hand calc (K)", n_hot["T_centerline"], T_cl, 0.03, "rel",
      f"(q' {q1 / 100:.1f} W/cm, wall {T_w:.1f} K)")

# 6. feedback slopes at the operating point vs OpenMC central differences (within 2 sigma)
dT = 0.01
a_c = (m.rho_cool(565.0 + dT) - m.rho_cool(565.0 - dT)) / (2 * dT) * 1e5
check("6a. coolant slope of the fit at 565 K vs OpenMC (pcm/K)", a_c, FB["alpha_cool_linear_pcm_per_K"],
      2 * FB["alpha_cool_central_sigma"], detail="(tol 2 sigma)")
# fuel: chord of the fitted curve vs the OpenMC chord between the two runs that bracket the reference temperature
TF0 = FB["T_fuel_ref_K"]
fp = sorted(FB["fuel_points"], key=lambda q: q["T_fuel_K"])
lo = max((q for q in fp if q["T_fuel_K"] < TF0), key=lambda q: q["T_fuel_K"])
hi = min((q for q in fp if q["T_fuel_K"] > TF0), key=lambda q: q["T_fuel_K"])
dTf = hi["T_fuel_K"] - lo["T_fuel_K"]
chord_data = (hi["drho_pcm"] - lo["drho_pcm"]) / dTf
chord_fit = (m.rho_fuel(hi["T_fuel_K"]) - m.rho_fuel(lo["T_fuel_K"])) / dTf * 1e5
check(f"6b. fuel chord {lo['T_fuel_K']:.0f}-{hi['T_fuel_K']:.0f} K, fit vs OpenMC (pcm/K)", chord_fit, chord_data,
      2 * np.hypot(lo["sigma_pcm"], hi["sigma_pcm"]) / dTf, detail="(tol 2 sigma)")

# 7. fitted coolant feedback vs the OpenMC points, and leave-one-out
pts = FB["cool_points"]
y = np.array([p["rho_water_gcc"] for p in pts]) - FB["rho_water_ref_gcc"]
r = np.array([p["drho_pcm"] for p in pts])
s = np.array([p["sigma_pcm"] for p in pts])
fit = FB["cool_g1_pcm_per_gcc"] * y + FB["cool_g2_pcm_per_gcc2"] * y ** 2
# only reactivity differences enter the PK model (the initial value is cancelled at t = 0), so allow the best
# constant offset between the curve and the points (it absorbs the base run's own statistical error)
off = float(np.sum((r - fit) / s ** 2) / np.sum(1 / s ** 2))
z = (r - fit - off) / s
check("7a. coolant fit vs OpenMC points, max |residual/sigma| (5 points)", float(np.max(np.abs(z))), 0.0, 2.5,
      detail=f"(residuals {np.round(r - fit - off, 1).tolist()} pcm, offset {off:.1f} pcm)")
zl = []
for k in range(len(pts)):
    keep = np.arange(len(pts)) != k
    p = np.polyfit(y[keep], r[keep], 2, w=1 / s[keep])
    zl.append((r[k] - np.polyval(p, y[k])) / s[k])
check("7b. leave-one-out prediction, max |error/sigma|", float(np.max(np.abs(zl))), 0.0, 3.0,
      detail=f"(per point {np.round(zl, 2).tolist()})")

# 8. late decay vs the inhour root at the instantaneous reactivity plus the prompt-jump term (drho/dt)/(beta - rho);
#    the remaining gap is the precursor groups still relaxing toward their asymptotic shape, so it shrinks with time
lam, bi, L = m.lam, m.beta_i, m.Lam
gaps = {}
for tq in (300.0, 600.0, 900.0):                 # fission power still far above the solver's noise floor
    h = 1.0
    w_run = (np.log(m.at(rb, tq + h)["p"]) - np.log(m.at(rb, tq - h)["p"])) / (2 * h)
    rho_q = m.at(rb, tq)["rho"]
    drdt = (m.at(rb, tq + h)["rho"] - m.at(rb, tq - h)["rho"]) / (2 * h)
    w_inh = brentq(lambda w: w * L + np.sum(bi * w / (w + lam)) - rho_q, -lam[0] + 1e-12, -1e-12)
    gaps[tq] = (w_run, w_inh + drdt / (m.beta - rho_q), rho_q / m.beta)
w_run, w_ref, rho_d = gaps[900.0]
check(f"8. d ln P/dt at 900 s vs inhour + prompt-jump term, rho = {rho_d:.2f} $ (1/s)", w_run, w_ref, 0.05, "rel",
      "(gap " + ", ".join(f"{(a - b) / b:+.1%} at {k:.0f} s" for k, (a, b, _) in gaps.items()) + ")")

# 9. after shutdown the fission power cannot fall faster than exp(-lambda_1 t) (course notes, Sec. 1.3): its
#    e-folding time over each decade must be at least 1/lambda_1 and approaches it as the reactivity grows negative
levels = (1e-2, 1e-3, 1e-4)
tl = [brentq(lambda tt, lv=lv: m.at(rb, tt)["p"] - lv, 1.0, 3600.0) for lv in levels]
for (a, b), (ta, tb) in zip(zip(levels, levels[1:]), zip(tl, tl[1:])):
    efold = (tb - ta) / np.log(a / b)
    check(f"9. e-folding time of fission power, {a:g} -> {b:g} P0, vs 1/lambda_1 (s)", efold, 1 / lam_1, 0.10, "rel",
          f"(from {ta:.0f} s to {tb:.0f} s; never below 1/lambda_1: {efold >= 1 / lam_1})")

# 10. precursors: larger decay constant -> faster decay, at every time after the drop
c = rb["c_rel"]
late = (t > 30.0) & (c.min(axis=0) > 1e-8)       # above the solver's noise floor
ordered = bool(np.all(np.diff(c[:, late], axis=0) <= 1e-12))
check("10. C_i/C_i(0) ordered by decay constant, 30 s < t, C_i > 1e-8 C_i(0) (1 = yes)", float(ordered), 1.0, 0.0,
      detail=f"(checked to t = {t[late][-1]:.0f} s)")

# 11. solver tolerance
rt = pk.ulohs(pk.Model()).run(12 * 3600.0, rtol=1e-10, max_step=5.0)
check("11a. end temperature, rtol 1e-8 vs 1e-10 + 5 s step cap (K)", rb["T_c"][-1], rt["T_c"][-1], 1e-3)
check("11b. fission power at 60 s from the dense solution, rtol 1e-8 vs 1e-10 (rel.)", m.at(rb, 60.0)["p"],
      m.at(rt, 60.0)["p"], 1e-6, "rel")

# 12. hot-channel discretization
shape = np.array(INP["hot_channel"]["hot_assembly_axial_shape"])
A_flow = INP["plant"]["core_flow_area_cm2"] / 1e4
args = (INP["hot_channel"]["F_dH"],)
ref60 = hc.channel(INP, *args, shape, m.Tin0, m.W, m.P0, m.p_sys, A_flow, gap_scale=GS)
s30 = shape.reshape(-1, 2).mean(axis=1)
s120 = np.repeat(shape, 2)
for lab, sh in (("30 nodes", s30), ("120 nodes", s120)):
    ch = hc.channel(INP, *args, sh, m.Tin0, m.W, m.P0, m.p_sys, A_flow, gap_scale=GS)
    check(f"12. hot-channel outlet, 60 vs {lab} (K)", ref60["T_outlet"], ch["T_outlet"], 0.05)
q1h, Tw = n_hot["q1_W_cm"] * 100.0, n_hot["T_wall"]
c21 = pin.temperatures(q1h, Tw, n_r=21)["T_fuel_avg"]      # the centerline itself does not depend on the rings
c81 = pin.temperatures(q1h, Tw, n_r=81)["T_fuel_avg"]
check("12. pellet average at the hot spot, 21 vs 81 radial rings (K)", c21, c81, 0.5)

# 13. noise in the 2-cm axial shape: smooth with a 3-node moving average and redo the hot channel
sm = np.convolve(np.pad(shape, 1, mode="edge"), np.ones(3) / 3, mode="valid")
sm *= shape.mean() / sm.mean()
ch_sm = hc.channel(INP, *args, sm, m.Tin0, m.W, m.P0, m.p_sys, A_flow, gap_scale=GS)
peak_sm = max(n["T_centerline"] for n in ch_sm["nodes"])
peak_raw = max(n["T_centerline"] for n in ref60["nodes"])
check("13. peak centerline, raw vs smoothed axial shape (K)", peak_raw, peak_sm, 40.0,
      detail="(difference = statistical noise in single 2-cm nodes; raw is the conservative value)")

# 14-16. heat-sink recovery at 30 min, restored instantly to full-power heat removal (10 t)
mr = pk.ulohs_recovery(pk.Model(), 1800.0, 0.0)
rr = mr.run(1800.0 + 3600.0, max_step=5.0)
v = mr.at(rr, 1800.0)
# zero-power critical temperature: fuel and coolant at the same T with zero total reactivity
T_star = brentq(lambda T: (mr.rho_fuel(T) - mr.rho_fuel(mr.Tf0) + mr.rho_cool(T) - mr.rho_cool(mr.Tc0)), 555.0, 600.0)
# cooling to T_star: all water and fuel lose their enthalpy above T_star at the restored full-power removal rate
E_cool = (mr.Mf * dH_f(T_star, v["T_f"]) + mr.Mcc * dH_w(T_star, v["T_c"]) + mr.ML * dH_w(T_star, v["T_in"]))
t_hand = E_cool / mr.Q_sink0
crit = np.nonzero((rr["t"] >= 1800.0) & (rr["rho"] >= 0))[0]
t_crit = brentq(lambda tt: mr.at(rr, tt)["rho"], rr["t"][crit[0] - 1], rr["t"][crit[0]]) - 1800.0
check("14. recovery: time to criticality vs cooling to T* (s)", t_crit, t_hand, 0.15, "rel",
      f"(T* = {T_star:.2f} K zero-power critical; coolant {v['T_c']:.1f} K at restart; nodes not uniform -> 15%)")
end = mr.at(rr, rr["t"][-1])
check("15a. recovery: fission power 1 h after restart (P/P0)", end["p"], 1.0, 0.01)
check("15b. recovery: core coolant 1 h after restart (K)", end["T_c"], mr.Tc0, 0.5)
check("15c. recovery: average fuel 1 h after restart (K)", end["T_f"], mr.Tf0, 0.5)
stored = (mr.Mf * dH_f(rr["T_f"][0], rr["T_f"][-1]) + mr.Mcc * dH_w(rr["T_c"][0], rr["T_c"][-1])
          + mr.ML * dH_w(rr["T_in"][0], rr["T_in"][-1]))
check("16. recovery: energy balance through the restart (J)", rr["e_net_s"][-1] * mr.P0, stored,
      1e-5 * abs(mr.Q_sink0 * 3600.0), detail="(tol 1e-5 of the heat removed in 1 h)")

os.makedirs(os.path.join(pk.HERE, "results"), exist_ok=True)
json.dump(checks, open(os.path.join(pk.HERE, "results", "sanity_checks.json"), "w"), indent=2)
n_fail = sum(not c["pass"] for c in checks)
print(f"\n{len(checks) - n_fail}/{len(checks)} sanity checks passed")
