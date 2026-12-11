"""Hot-channel and fuel-centerline check for the NUCE 403 micro-PWR at full power (steady state).

Hot channel = the unit-cell subchannel around the hottest pin, with no mixing or cross-flow credit (conservative):
    bulk:    w c_p dT_b/dz = q'(z),  w = G (p^2 - pi r_co^2),  G = W / A_flow (uniform inlet mass flux)
             q'(z) = q'_avg F_dH s(z), s = axial shape of the assembly holding the hottest pin (mean 1)
    wall:    single phase T_w = T_b + q''/h, h from Dittus-Boelter on the unit-cell hydraulic diameter;
             if that is above T_sat + dT_JL, nucleate boiling holds the wall at T_sat + dT_JL (Jens-Lottes)
    clad:    T_ci = T_w + q' ln(r_co/r_ci) / (2 pi k_clad)              k_clad: MATPRO Zircaloy-4
    gap:     T_s = T_ci + q' / (2 pi r_g h_gap), h_gap = k_He / delta    as-modelled 84 um gap, no closure credit
    pellet:  int_{T_s}^{T(r)} k_UO2 dT = q'/(4 pi) (1 - r^2/r_f^2)      k_UO2: Fink (2000), 95% TD; flat q'''
Gap calibration: the fresh 84-um helium gap gives a core-average fuel temperature of about 654 K at 30 W/cm (baseline
555/575 K flow). The group
uses 900 K (OpenMC HFP state and point-kinetics T_f0), so run_check scales the gap resistance until the average pin's
fuel averages that temperature; the hot spot is then consistent with (and more conservative than) the fresh-gap value,
which is still reported under "best_estimate".
Water: IAPWS-IF97 density and c_p (pk_solver.water), IAPWS 2008 viscosity, IAPWS 2011 thermal conductivity
(critical-enhancement terms omitted; they are small here and omitting them lowers h slightly: conservative).

Usage:
    python hot_channel.py --from-openmc <pin_power.npz>   store peaking factors from the OpenMC pin-power run
    python hot_channel.py                                 hot-channel check with the stored factors
"""
import argparse
import json
import os

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

import pk_solver as pk

T_MELT_UO2 = 3113.0          # K, unirradiated UO2 (2840 C)
_trapz = getattr(np, "trapezoid", None) or np.trapz


# ------------------------------------------------------------------ material properties
def viscosity(T, rho):
    """Water viscosity (Pa s), IAPWS 2008 (mu0 * mu1; critical enhancement mu2 omitted)."""
    tb, rb = T / 647.096, rho / 322.0
    mu0 = 100.0 * np.sqrt(tb) / (1.67752 + 2.20462 / tb + 0.6366564 / tb ** 2 - 0.241605 / tb ** 3)
    H = np.array([[5.20094e-1, 2.22531e-1, -2.81378e-1, 1.61913e-1, -3.25372e-2, 0.0, 0.0],
                  [8.50895e-2, 9.99115e-1, -9.06851e-1, 2.57399e-1, 0.0, 0.0, 0.0],
                  [-1.08374, 1.88797, -7.72479e-1, 0.0, 0.0, 0.0, 0.0],
                  [-2.89555e-1, 1.26613, -4.89837e-1, 0.0, 6.98452e-2, 0.0, -4.35673e-3],
                  [0.0, 0.0, -2.57040e-1, 0.0, 0.0, 8.72102e-3, 0.0],
                  [0.0, 1.20573e-1, 0.0, 0.0, 0.0, 0.0, -5.93264e-4]])
    a = (1.0 / tb - 1.0) ** np.arange(6)
    b = (rb - 1.0) ** np.arange(7)
    return mu0 * np.exp(rb * (a @ H @ b)) * 1e-6


def conductivity(T, rho):
    """Water thermal conductivity (W/m/K), IAPWS 2011 (lambda0 * lambda1; critical enhancement omitted)."""
    tb, rb = T / 647.096, rho / 322.0
    L0 = [2.443221e-3, 1.323095e-2, 6.770357e-3, -3.454586e-3, 4.096266e-4]
    lam0 = np.sqrt(tb) / sum(l / tb ** k for k, l in enumerate(L0))
    L = np.array([[1.60397357, -0.646013523, 0.111443906, 0.102997357, -0.0504123634, 0.00609859258],
                  [2.33771842, -2.78843778, 1.53616167, -0.463045512, 0.0832827019, -0.00719201245],
                  [2.19650529, -4.54580785, 3.55777244, -1.40944978, 0.275418278, -0.0205938816],
                  [-1.21051378, 1.60812989, -0.621178141, 0.0716373224, 0.0, 0.0],
                  [-2.7203370, 4.57586331, -3.18369245, 1.1168348, -0.19268305, 0.012913842]])
    a = (1.0 / tb - 1.0) ** np.arange(5)
    b = (rb - 1.0) ** np.arange(6)
    return lam0 * np.exp(rb * (a @ L @ b)) * 1e-3


def k_uo2(T):
    """UO2 thermal conductivity (W/m/K), Fink (2000), 95% theoretical density."""
    t = T / 1000.0
    return 100.0 / (7.5408 + 17.692 * t + 3.6142 * t * t) + 6400.0 / t ** 2.5 * np.exp(-16.35 / t)


def k_zry(T):
    """Zircaloy-4 thermal conductivity (W/m/K), MATPRO."""
    return 7.51 + 2.09e-2 * T - 1.45e-5 * T ** 2 + 7.67e-9 * T ** 3


def k_he(T):
    """Helium thermal conductivity (W/m/K), MATPRO."""
    return 2.639e-3 * T ** 0.7085


def h_dittus_boelter(G, Dh, T, p):
    rho, cp = pk.water(T, p)
    mu, k = viscosity(T, rho), conductivity(T, rho)
    Re, Pr = G * Dh / mu, cp * mu / k
    return 0.023 * Re ** 0.8 * Pr ** 0.4 * k / Dh, Re, Pr


def dT_jens_lottes(q2, p):
    """Wall superheat above T_sat in fully developed nucleate boiling (K); q2 in W/m2, p in MPa."""
    return 25.0 * (q2 / 1e6) ** 0.25 * np.exp(-p / 6.2)


# ------------------------------------------------------------------ pin conduction
class Pin:
    def __init__(self, inp, gap_scale=1.0):
        """gap_scale multiplies the gap's thermal resistance (1 = fresh, open helium gap). Used to make the pin model
        reproduce an assumed core-average fuel temperature (see calibrate_gap)."""
        self.gap_scale = gap_scale
        g = inp["pin"]
        self.rf, self.rci, self.rco = g["r_fuel_cm"] / 100, g["r_clad_in_cm"] / 100, g["r_clad_out_cm"] / 100
        self.pitch = g["pitch_cm"] / 100
        self.n_pins = g["n_fuel_pins"]
        self.A_cell = self.pitch ** 2 - np.pi * self.rco ** 2          # m2, unit-cell flow area
        self.Dh = 4 * self.A_cell / (2 * np.pi * self.rco)             # m

    def temperatures(self, q1, T_w, n_r=21):
        """Clad-inner, fuel-surface, centerline and volume-average fuel temperature for linear power q1 (W/m)."""
        T_ci = T_w
        for _ in range(30):
            T_ci_new = T_w + q1 * np.log(self.rco / self.rci) / (2 * np.pi * k_zry(0.5 * (T_w + T_ci)))
            if abs(T_ci_new - T_ci) < 1e-6:
                break
            T_ci = T_ci_new
        delta, r_g = self.rci - self.rf, 0.5 * (self.rci + self.rf)
        T_s = T_ci
        for _ in range(50):
            T_s_new = T_ci + q1 * self.gap_scale / (2 * np.pi * r_g * k_he(0.5 * (T_ci + T_s)) / delta)
            if abs(T_s_new - T_s) < 1e-6:
                break
            T_s = T_s_new
        u = np.linspace(0.0, 1.0, n_r)          # u = (r/r_f)^2: equal-area rings, so the volume average is int T du

        def T_at(target):                    # temperature where int_{T_s}^{T} k dT = target
            if target <= 0:
                return T_s
            return brentq(lambda T: quad(k_uo2, T_s, T)[0] - target, T_s, T_s + 5000.0)
        prof = np.array([T_at(q1 / (4 * np.pi) * (1 - ui)) for ui in u])
        T_avg = _trapz(prof, u)
        return {"T_clad_in": T_ci, "T_fuel_surface": T_s, "T_centerline": prof[0], "T_fuel_avg": T_avg}


def channel(inp, F_dH, shape, T_in, W, P0, p_sys, A_flow_m2, gap_scale=1.0):
    """March up one subchannel. shape: relative axial power (mean 1) on equal nodes over the active height."""
    pin = Pin(inp, gap_scale)
    H = inp["plant"]["core_height_cm"] / 100
    nz = len(shape)
    dz = H / nz
    z = (np.arange(nz) + 0.5) * dz - H / 2
    q1_avg = P0 / (pin.n_pins * H)
    G = W / A_flow_m2
    w = G * pin.A_cell
    T_sat = pk.t_sat(p_sys)
    T_b_in = T_in
    rows = []
    for i in range(nz):
        q1 = q1_avg * F_dH * shape[i]
        # bulk temperature at the node centre and outlet (energy balance with c_p at the local temperature)
        T_mid = T_b_in
        for _ in range(20):
            T_mid = T_b_in + 0.5 * q1 * dz / (w * pk.water(T_mid, p_sys)[1])
        T_b_out = T_b_in + q1 * dz / (w * pk.water(T_mid, p_sys)[1])
        q2 = q1 / (2 * np.pi * pin.rco)
        h, Re, Pr = h_dittus_boelter(G, pin.Dh, T_mid, p_sys)
        T_w_1ph = T_mid + q2 / h
        T_w_nb = T_sat + dT_jens_lottes(q2, p_sys)
        boiling = T_w_1ph > T_w_nb
        T_w = T_w_nb if boiling else T_w_1ph
        rows.append(dict(z_cm=100 * z[i], q1_W_cm=q1 / 100, q2_kW_m2=q2 / 1e3, T_bulk=T_mid, h=h, Re=Re, Pr=Pr,
                         T_wall=T_w, T_wall_single_phase=T_w_1ph, nucleate_boiling=bool(boiling),
                         **pin.temperatures(q1, T_w)))
        T_b_in = T_b_out
    return {"T_outlet": T_b_in, "mass_flux_kg_m2s": G, "subchannel_flow_kg_s": w, "q1_avg_W_cm": q1_avg / 100,
            "nodes": rows}


# ------------------------------------------------------------------ peaking factors from OpenMC
def peaking_from_openmc(npz_path, n_fuel_pins=5544):
    d = np.load(npz_path)
    pin2, pin2_sd, pin3, pin3_sd, asm3 = d["pin2"], d["pin2_sd"], d["pin3"], d["pin3_sd"], d["asm3"]
    fuel = pin2 > 0
    if fuel.sum() != n_fuel_pins:
        raise ValueError(f"found {fuel.sum()} fuelled pin positions, expected {n_fuel_pins}")
    mean2 = pin2[fuel].mean()
    j, i = np.unravel_index(np.argmax(np.where(fuel, pin2, 0)), pin2.shape)
    F_dH, F_dH_sd = pin2[j, i] / mean2, pin2_sd[j, i] / mean2
    aj, ai = j // 17, i // 17                                         # assembly holding the hottest pin
    asm_pins = pin2[17 * aj:17 * aj + 17, 17 * ai:17 * ai + 17]
    intra = pin2[j, i] / asm_pins[asm_pins > 0].mean()
    shape = asm3[:, aj, ai] / asm3[:, aj, ai].mean()
    fuel3 = np.broadcast_to(fuel, pin3.shape)
    mean3 = pin3[fuel3].mean()
    k = np.unravel_index(np.argmax(np.where(fuel3, pin3, 0)), pin3.shape)
    radial_asm = asm3.sum(axis=0)
    fa = radial_asm > 0
    # the hottest single pin is biased high (maximum of many noisy tallies); the core is 8-fold symmetric, so the
    # mean of the hot pin's symmetric copies is the unbiased estimate
    n = pin2.shape[0] - 1
    orbit = sorted({(j, i), (i, j), (n - j, i), (j, n - i), (n - j, n - i), (i, n - j), (n - i, j), (n - i, n - j)})
    sym = np.array([pin2[p] for p in orbit]) / mean2
    sym_sd = float(np.sqrt(np.sum([pin2_sd[p] ** 2 for p in orbit]))) / len(orbit) / mean2
    return {"F_dH": float(F_dH), "F_dH_sigma": float(F_dH_sd),
            "F_dH_symmetric_mean": float(sym.mean()), "F_dH_symmetric_sigma": sym_sd,
            "F_dH_note": (f"F_dH is the hottest single pin, the maximum of {n_fuel_pins} noisy tallies, so it reads "
                          f"high; the mean of its {len(orbit)} symmetric copies, {sym.mean():.3f} +/- {sym_sd:.3f}, "
                          f"is the unbiased estimate. The hot-channel check uses the maximum (conservative)"),
            "hot_pin_index_yx": [int(j), int(i)],
            "hot_assembly_index_yx": [int(aj), int(ai)], "intra_assembly_peaking": float(intra),
            "radial_assembly_peak": float(radial_asm[fa].max() / radial_asm[fa].mean()),
            "hot_assembly_axial_shape": [float(v) for v in shape],
            "F_z_hot_assembly": float(shape.max()),
            "F_Q_product": float(F_dH * shape.max()),
            "F_Q_direct_6cm": float(pin3[k] / mean3), "F_Q_direct_sigma": float(pin3_sd[k] / mean3),
            "F_Q_direct_location_zyx": [int(v) for v in k]}


# ------------------------------------------------------------------ check
def calibrate_gap(inp, m, target_K, A_flow):
    """Gap-resistance multiplier that makes the average pin's volume-average fuel temperature equal target_K."""
    shape = np.array(inp["hot_channel"]["core_axial_shape"])

    def f(s):
        ch = channel(inp, 1.0, shape, m.Tin0, m.W, m.P0, m.p_sys, A_flow, gap_scale=s)
        return float(np.mean([n["T_fuel_avg"] for n in ch["nodes"]])) - target_K
    if f(1.0) >= 0:
        return 1.0
    return float(brentq(f, 1.0, 100.0, xtol=1e-4))


def run_check(inp=None, T_in=None, T_out=None, calibrate=True):
    """Hot channel at full power. With calibrate, the gap resistance is scaled so the average pin's fuel averages the
    plant's T_fuel_avg_K (the temperature the point-kinetics model and OpenMC use); the fresh-gap result is kept
    under "best_estimate"."""
    inp = inp or json.load(open(pk.INPUTS))
    hc = inp["hot_channel"]
    m = pk.Model(T_in_K=T_in, T_out_K=T_out)
    A_flow = inp["plant"]["core_flow_area_cm2"] / 1e4
    hot_shape, core_shape = np.array(hc["hot_assembly_axial_shape"]), np.array(hc["core_axial_shape"])
    best_hot = channel(inp, hc["F_dH"], hot_shape, m.Tin0, m.W, m.P0, m.p_sys, A_flow)
    best_avg = channel(inp, 1.0, core_shape, m.Tin0, m.W, m.P0, m.p_sys, A_flow)
    scale = calibrate_gap(inp, m, m.Tf0, A_flow) if calibrate else 1.0
    hot = channel(inp, hc["F_dH"], hot_shape, m.Tin0, m.W, m.P0, m.p_sys, A_flow, gap_scale=scale)
    avg = channel(inp, 1.0, core_shape, m.Tin0, m.W, m.P0, m.p_sys, A_flow, gap_scale=scale)
    best = {"gap_scale": 1.0,
            "peak_centerline_K": max(n["T_centerline"] for n in best_hot["nodes"]),
            "fuel_avg_K_volume_weighted": float(np.mean([n["T_fuel_avg"] for n in best_avg["nodes"]])),
            "note": "fresh, open helium gap (84 um), no calibration"}
    T_sat = m.Tsat
    nodes = hot["nodes"]
    i_cl = int(np.argmax([n["T_centerline"] for n in nodes]))
    onb = [n["z_cm"] for n in nodes if n["T_wall_single_phase"] > T_sat]
    nb = [n["z_cm"] for n in nodes if n["nucleate_boiling"]]
    bulk = [n["z_cm"] for n in nodes if n["T_bulk"] > T_sat]          # bulk boiling: liquid model invalid there
    q1w = np.array([n["q1_W_cm"] for n in avg["nodes"]])
    tav = np.array([n["T_fuel_avg"] for n in avg["nodes"]])
    return {
        "inputs": {"T_in_K": m.Tin0, "T_out_K": m.Tout0, "core_flow_kg_s": m.W, "F_dH": hc["F_dH"],
                   "F_z_hot_assembly": max(hc["hot_assembly_axial_shape"]),
                   "F_Q_used": hc["F_dH"] * max(hc["hot_assembly_axial_shape"]), "T_sat_K": T_sat,
                   "T_fuel_avg_target_K": m.Tf0, "gap_scale": scale},
        "best_estimate": best,
        "hot_channel": {"T_outlet_K": hot["T_outlet"], "margin_to_T_sat_K": T_sat - hot["T_outlet"],
                        "dT_ratio_to_core": (hot["T_outlet"] - m.Tin0) / (m.Tout0 - m.Tin0),
                        "mass_flux_kg_m2s": hot["mass_flux_kg_m2s"],
                        "peak_q1_W_cm": max(n["q1_W_cm"] for n in nodes),
                        "peak_q2_kW_m2": max(n["q2_kW_m2"] for n in nodes),
                        "peak_centerline_K": nodes[i_cl]["T_centerline"], "peak_centerline_z_cm": nodes[i_cl]["z_cm"],
                        "margin_to_melting_K": T_MELT_UO2 - nodes[i_cl]["T_centerline"],
                        "peak_wall_K": max(n["T_wall"] for n in nodes),
                        "peak_wall_single_phase_K": max(n["T_wall_single_phase"] for n in nodes),
                        "wall_above_T_sat_z_cm": [min(onb), max(onb)] if onb else None,
                        "nucleate_boiling_z_cm": [min(nb), max(nb)] if nb else None,
                        "bulk_above_T_sat_z_cm": [min(bulk), max(bulk)] if bulk else None,
                        "validity_note": None if not bulk else (
                            "bulk coolant passes T_sat in this channel: above that height the liquid-only march "
                            "(IAPWS-IF97 region 1) is not physical, so the outlet temperature only signals failure"),
                        "Re_range": [min(n["Re"] for n in nodes), max(n["Re"] for n in nodes)],
                        "h_range_W_m2K": [min(n["h"] for n in nodes), max(n["h"] for n in nodes)]},
        "average_pin": {"T_outlet_K": avg["T_outlet"],
                        "fuel_avg_K_volume_weighted": float(tav.mean()),
                        "fuel_avg_K_power_weighted": float((tav * q1w).sum() / q1w.sum()),
                        "peak_centerline_K": max(n["T_centerline"] for n in avg["nodes"]),
                        "note": "volume-weighted average is calibrated to the plant T_fuel_avg_K via gap_scale"},
        "hot_nodes": nodes, "average_nodes": avg["nodes"]}


def plot_profile(res, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 15, "axes.labelsize": 16, "legend.fontsize": 12, "lines.linewidth": 2.2})
    n = res["hot_nodes"]
    z = [v["z_cm"] for v in n]
    fig, ax = plt.subplots(figsize=(8.5, 6.5))
    ax.plot([v["T_centerline"] for v in n], z, label="fuel centerline")
    ax.plot([v["T_fuel_surface"] for v in n], z, label="fuel surface")
    ax.plot([v["T_wall"] for v in n], z, label="clad outer wall")
    ax.plot([v["T_bulk"] for v in n], z, label="coolant (bulk)")
    T_sat = res["inputs"]["T_sat_K"]
    ax.axvline(T_sat, color="k", ls="-.", lw=1.4)
    ax.text(T_sat + 8, -55, f"$T_{{sat}}$ = {T_sat:.1f} K", fontsize=13)
    ax.set_xlabel("temperature (K)")
    ax.set_ylabel("height from core mid-plane (cm)")
    ax.set_title(f"Hot channel at full power, inlet/outlet {res['inputs']['T_in_K']:.0f}/"
                 f"{res['inputs']['T_out_K']:.0f} K\n($F_{{\\Delta H}}$ = {res['inputs']['F_dH']:.2f}, "
                 f"$F_Q$ = {res['inputs']['F_Q_used']:.2f}, average fuel {res['inputs']['T_fuel_avg_target_K']:.0f} K, "
                 f"no mixing credit)", fontsize=14)
    ax.grid(alpha=0.3); ax.legend(loc="center right")
    fig.tight_layout(); fig.savefig(path, dpi=200); plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--from-openmc", help="pin_power.npz from openmc-work/hot_channel/run_hot_channel.py")
    a = ap.parse_args()
    if a.from_openmc:
        inp = json.load(open(pk.INPUTS))
        pf = peaking_from_openmc(a.from_openmc, inp["pin"]["n_fuel_pins"])
        asm3 = np.load(a.from_openmc)["asm3"]
        core = asm3.sum(axis=(1, 2))
        pf["core_axial_shape"] = [float(v) for v in core / core.mean()]
        where = "/".join(os.path.normpath(os.path.abspath(a.from_openmc)).replace("\\", "/").split("/")[-3:])
        pf["source"] = (f"OpenMC 0.15.3 pin-power run at the HFP two-bank critical state ({where}); kappa-fission "
                        f"on an 85x85 pin mesh, an 85x85x20 pin mesh and a 5x5x60 assembly mesh")
        inp["hot_channel"] = pf
        json.dump(inp, open(pk.INPUTS, "w"), indent=2)
        print(json.dumps({k: v for k, v in pf.items() if "shape" not in k}, indent=1))
        return
    res = run_check()
    out = os.path.join(pk.HERE, "results")
    os.makedirs(out, exist_ok=True)
    json.dump(res, open(os.path.join(out, "hot_channel.json"), "w"), indent=2)
    plot_profile(res, os.path.join(out, "hot_channel_profile.png"))
    print(json.dumps({k: res[k] for k in ("inputs", "hot_channel", "average_pin")}, indent=1))


if __name__ == "__main__":
    main()
