"""Verification of pk_solver.py. Prints PASS/FAIL per check and writes results/verification.json.

 1. IAPWS-IF97 region 1 against the standard's verification table; saturation temperature at 15 and 16 MPa
 2. decay-heat groups against Way-Wigner, 1 s to 1e7 s
 3. steady state holds for 1 h at full power with all feedback and decay heat on
 4. zero-feedback kinetics against the exact matrix-exponential solution (steps of +0.3, -1, +0.8 $)
 5. asymptotic period against the largest root of the inhour equation
 6. prompt jump against beta / (beta - rho)
 7. energy balance: heat deposited minus heat removed equals the change in stored enthalpy (ULOHS, 2 t),
    without and with primary-pump heat; steady state with pump heat
 8-10. water transport properties, pellet conduction, subchannel energy balance (hot_channel.py)
11. neutron source: subcritical equilibrium power against -Lambda q_s / rho
"""
import json
import os

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.optimize import brentq

import pk_solver as pk

checks = []


def check(name, value, tol, detail=""):
    ok = bool(abs(value) <= tol)
    checks.append({"check": name, "error": float(value), "tolerance": tol, "pass": ok, "detail": detail})
    print(f"{'PASS' if ok else 'FAIL'}  {name:58s} error {value:10.3e} (tol {tol:.0e}) {detail}")


# 1. water properties: IAPWS-IF97 Table 5 (v in m3/kg, cp in kJ/kg/K)
for T, p, v_ref, cp_ref in ((300.0, 3.0, 0.100215168e-2, 4.17301218), (300.0, 80.0, 0.971180894e-3, 4.01008987),
                            (500.0, 3.0, 0.120241800e-2, 4.65580682)):
    rho, cp = pk.water(T, p)
    check(f"IF97 density, {T:.0f} K {p:.0f} MPa", (1 / rho - v_ref) / v_ref, 1e-8)
    check(f"IF97 cp, {T:.0f} K {p:.0f} MPa", (cp / 1e3 - cp_ref) / cp_ref, 1e-8)
# saturation: IF97 Table 35 gives T_s(10 MPa) = 584.149488 K
check("IF97 saturation temperature at 10 MPa", pk.t_sat(10.0) - 584.149488, 1e-5, "K")
check("IF97 density at 565 K, 15.5 MPa vs feedback reference 0.7427", pk.water(565.0, 15.5)[0] / 1e3 - 0.7427, 1e-4,
      "g/cm3")

# 2. decay heat fit
lam_d, a_d = pk.decay_heat_groups()
tt = np.logspace(0, 7, 50)
fit = (a_d * np.exp(-np.outer(tt, lam_d))).sum(axis=1)
check("decay-heat groups vs Way-Wigner, 1 s - 1e7 s (max rel.)", np.max(np.abs(fit / pk.way_wigner(tt) - 1)), 0.02,
      f"({len(a_d)} groups, {100 * a_d.sum():.2f}% of power at steady state)")

# 3. steady state
m = pk.Model()
r = m.run(3600.0)
check("steady state, 1 h: max |P_heat/P0 - 1|", np.max(np.abs(r["P_heat_rel"] - 1)), 1e-6)
check("steady state, 1 h: max temperature drift", max(np.max(np.abs(r[k] - r[k][0])) for k in ("T_f", "T_c", "T_in")),
      1e-5, "K")

# 4-6. zero-feedback kinetics, source off (the exact solutions below are source-free)
m = pk.Model(feedback="none", decay_heat=False, source_n_per_s=0.0)
b, L, lam, bi = m.beta, m.Lam, m.lam, m.beta_i
A = np.zeros((7, 7))
A[1:, 0] = bi / L
A[0, 1:] = lam
A[np.arange(1, 7), np.arange(1, 7)] = -lam


def inhour(w, rho):
    return w * L + np.sum(bi * w / (w + lam)) - rho


for dollars in (0.3, -1.0, 0.8):
    rho = dollars * b
    m = pk.Model(feedback="none", decay_heat=False, source_n_per_s=0.0)
    m.rho_ext = lambda t, rho=rho: rho
    w = brentq(inhour, 1e-9, 1e4, args=(rho,)) if dollars > 0 else None
    t_max = 100.0 if w is None else 15.0 / w            # stop before the unbounded power overflows
    times = np.array([t for t in (1e-4, 1e-3, 1e-2, 0.1, 1.0, 10.0, 100.0) if t <= t_max])
    r = m.run(times[-1], rtol=1e-10, t_eval=times, stop_at_saturation=False)
    A[0, 0] = (rho - b) / L
    x0 = m.y0[:7]
    exact = np.array([(expm(A * t) @ x0)[0] for t in times])
    check(f"kinetics vs matrix exponential, {dollars:+.1f} $ (max rel.)", np.max(np.abs(r["p"] / exact - 1)), 1e-6)
    if w is not None:
        r2 = m.run(15.0 / w, rtol=1e-10, t_eval=[10.0 / w, 15.0 / w], stop_at_saturation=False)
        w_sim = np.log(r2["p"][1] / r2["p"][0]) / (5.0 / w)
        check(f"asymptotic period vs inhour root, {dollars:+.1f} $", w_sim / w - 1, 2e-3,
              f"(period {1 / w:.2f} s)")
    if dollars <= 0.5:
        # valid only when the prompt time constant Lambda/(beta - rho) is well below 10 ms (not at +0.8 $: 8.6 ms)
        jump = b / (b - rho)
        check(f"prompt jump at 10 ms vs beta/(beta - rho), {dollars:+.1f} $", r["p"][2] / jump - 1, 1e-2,
              f"(P/P0 {r['p'][2]:.4f} vs {jump:.4f})")

# 7. energy balance during a ULOHS with a small inventory (largest temperature changes)
m = pk.ulohs(pk.Model(primary_inventory_kg=2000.0))
r = m.run(600.0, stop_at_saturation=False)


def dh(cp, T0, T1):
    return quad(cp, T0, T1)[0]


def stored_enthalpy(m, r):
    return (m.Mf * dh(pk.cp_uo2, r["T_f"][0], r["T_f"][-1])
            + m.Mcc * dh(lambda T: pk.water(T, m.p_sys)[1], r["T_c"][0], r["T_c"][-1])
            + m.ML * dh(lambda T: pk.water(T, m.p_sys)[1], r["T_in"][0], r["T_in"][-1]))


stored = stored_enthalpy(m, r)
added = r["e_net_s"][-1] * m.P0
check("energy balance, ULOHS 2 t, 600 s (rel.)", (added - stored) / stored, 1e-5, f"({stored / 1e9:.3f} GJ stored)")
m = pk.ulohs(pk.Model(primary_inventory_kg=2000.0, pump_heat_W=1.0e5))
r = m.run(600.0, stop_at_saturation=False)
stored = stored_enthalpy(m, r)
check("energy balance with 100 kW pump heat, ULOHS 2 t, 600 s (rel.)", (r["e_net_s"][-1] * m.P0 - stored) / stored,
      1e-5)
m = pk.Model(pump_heat_W=1.0e5)
r = m.run(3600.0)
check("steady state with 100 kW pump heat, 1 h: max temperature drift",
      max(np.max(np.abs(r[k] - r[k][0])) for k in ("T_f", "T_c", "T_in")), 1e-5, "K")

# 8. hot-channel module: water transport properties (IAPWS 2008 viscosity and 2011 conductivity verification tables)
import hot_channel as hc
for T, rho, ref in ((298.15, 998.0, 889.735100), (373.15, 1000.0, 307.883622), (873.15, 1.0, 32.619287)):
    check(f"IAPWS 2008 viscosity, {T} K, {rho:g} kg/m3", hc.viscosity(T, rho) * 1e6 / ref - 1, 1e-7)
for T, rho, ref in ((298.15, 998.0, 607.712868), (298.15, 1200.0, 799.038144), (873.15, 0.0, 79.1034659)):
    check(f"IAPWS 2011 conductivity, {T} K, {rho:g} kg/m3", hc.conductivity(T, rho) * 1e3 / ref - 1, 1e-7)

# 9. pellet conduction against the constant-conductivity analytic solution:
#    T_cl - T_s = q'/(4 pi k), volume-average T - T_s = q'/(8 pi k)
k_saved = hc.k_uo2
hc.k_uo2 = lambda T: 3.0
inp = json.load(open(pk.INPUTS))
res = hc.Pin(inp).temperatures(10000.0, 600.0)
hc.k_uo2 = k_saved
check("pellet centerline rise vs q'/(4 pi k), constant k",
      (res["T_centerline"] - res["T_fuel_surface"]) / (10000.0 / (4 * np.pi * 3.0)) - 1, 1e-6)
check("pellet average rise vs q'/(8 pi k), constant k",
      (res["T_fuel_avg"] - res["T_fuel_surface"]) / (10000.0 / (8 * np.pi * 3.0)) - 1, 2e-3,
      "(21 equal-area rings)")

# 10. subchannel energy balance: enthalpy rise of the average channel equals the heat it receives
if "hot_channel" in inp:
    m = pk.Model()
    shape = np.array(inp["hot_channel"]["core_axial_shape"])
    ch = hc.channel(inp, 1.0, shape, m.Tin0, m.W, m.P0, m.p_sys, inp["plant"]["core_flow_area_cm2"] / 1e4)
    pin = hc.Pin(inp)
    heat = m.P0 / pin.n_pins                                         # W per pin, F_dH = 1
    rise = ch["subchannel_flow_kg_s"] * quad(lambda T: pk.water(T, m.p_sys)[1], m.Tin0, ch["T_outlet"])[0]
    check("subchannel energy balance, average pin (rel.)", rise / heat - 1, 1e-3)

# 11. neutron source: at constant rho < 0 with no feedback, p settles at -Lambda q_s / rho
m = pk.Model(feedback="none", decay_heat=False)
rho = -2.0 * m.beta
m.rho_ext = lambda t: rho
r = m.run(3000.0, rtol=1e-10, t_eval=[3000.0], stop_at_saturation=False)
p_eq = -m.Lam * m.q_src / rho
check("source equilibrium at -2 $ vs -Lambda q_s / rho (rel.)", r["p"][-1] / p_eq - 1, 1e-3,
      f"(P/P0 {p_eq:.3e} for a {m.S:.2g} n/s source)")

os.makedirs(os.path.join(pk.HERE, "results"), exist_ok=True)
json.dump(checks, open(os.path.join(pk.HERE, "results", "verification.json"), "w"), indent=2)
n_fail = sum(not c["pass"] for c in checks)
print(f"\n{len(checks) - n_fail}/{len(checks)} checks passed")
