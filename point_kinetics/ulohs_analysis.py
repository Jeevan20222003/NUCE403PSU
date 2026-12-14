"""ULOHS safety analysis: baseline, sensitivity table, pass/fail criteria and figures.

Scenario and criteria come from pk_inputs.json ("scenario", "criteria"); hot-channel factors from
pk_inputs.json["hot_channel"] (stored by `python hot_channel.py --from-openmc ...`).
Decay heat is not modeled (pk_solver.py): once fission stops nothing heats the primary water, so every case settles
at a new uniform temperature.
Writes to results/:
    ulohs_analysis.json        every case: plant description, metrics, criteria
    ulohs_sensitivity.csv/.md  sensitivity table
    ulohs_power.png, ulohs_precursors.png, ulohs_temperatures.png, ulohs_reactivity.png, ulohs_inventory.png
    hot_channel.json, hot_channel_profile.png (steady-state hot channel, baseline flow)
    hot_channel_options.md, hot_channel_profile_545_585K.png (steady-state hot channel for other core temperature rises)
"""
import csv
import json
import os

import numpy as np
from scipy.optimize import brentq

import hot_channel as hc
import pk_solver as pk

OUT = os.path.join(pk.HERE, "results")
TEND = 4 * 3600.0           # every case has settled long before
T_FIG = 3600.0              # baseline figures end at 1 h: the transient has settled long before
INP = json.load(open(pk.INPUTS))
KIN, FB = INP["kinetics"], INP["feedback"]
S_BETA = float(np.sqrt(np.sum(np.square(KIN["beta_i_sigma"]))) / np.sum(KIN["beta_i"]))
S_LAM = KIN["Lambda_sigma_s"] / KIN["Lambda_s"]
S_FUEL = abs(FB["fuel_A_sigma"] / FB["fuel_A_pcm_per_sqrtK"])
S_COOL = FB.get("cool_rel_sigma", 0.0116)

# name: (label, Model keywords, ULOHS keywords)
CASES = {
    "base": ("Baseline: 10 t, 555/575 K", {}, {}),
    "inv2": ("Primary inventory 2 t", {"primary_inventory_kg": 2000.0}, {}),
    "inv5": ("Primary inventory 5 t", {"primary_inventory_kg": 5000.0}, {}),
    "inv20": ("Primary inventory 20 t", {"primary_inventory_kg": 20000.0}, {}),
    "beta_p": (f"beta_eff +1 sigma (+{100 * S_BETA:.1f}%)", {"beta_scale": 1 + S_BETA}, {}),
    "beta_m": (f"beta_eff -1 sigma (-{100 * S_BETA:.1f}%)", {"beta_scale": 1 - S_BETA}, {}),
    "lam_p": (f"Lambda +1 sigma (+{100 * S_LAM:.1f}%)", {"Lambda_scale": 1 + S_LAM}, {}),
    "lam_m": (f"Lambda -1 sigma (-{100 * S_LAM:.1f}%)", {"Lambda_scale": 1 - S_LAM}, {}),
    "fuel_p": (f"Fuel feedback +1 sigma (+{100 * S_FUEL:.0f}%)", {"fuel_scale": 1 + S_FUEL}, {}),
    "fuel_m": (f"Fuel feedback -1 sigma (-{100 * S_FUEL:.0f}%)", {"fuel_scale": 1 - S_FUEL}, {}),
    "cool_p": (f"Coolant feedback +1 sigma (+{100 * S_COOL:.1f}%)", {"cool_scale": 1 + S_COOL}, {}),
    "cool_m": (f"Coolant feedback -1 sigma (-{100 * S_COOL:.1f}%)", {"cool_scale": 1 - S_COOL}, {}),
    "linear": ("Constant coefficients (slide 17 form)", {"feedback": "linear"}, {}),
}
DT_OPTIONS = {"40 K (545/585 K, first choice)": (545.0, 585.0), "20 K (555/575 K, baseline)": (555.0, 575.0),
              "10 K (560/570 K)": (560.0, 570.0)}


def first_crossing(t, x, level, f=None):
    """First time x(t) rises through level; None if it never does. With f (a continuous x(t)), the crossing is
    refined by root finding between the bracketing solver steps, otherwise linearly interpolated."""
    above = np.nonzero(x >= level)[0]
    if len(above) == 0:
        return None
    i = above[0]
    if i == 0:
        return float(t[0])
    if f is not None:
        return float(brentq(lambda tt: f(tt) - level, t[i - 1], t[i], xtol=1e-6))
    return float(t[i - 1] + (level - x[i - 1]) * (t[i] - t[i - 1]) / (x[i] - x[i - 1]))


def metrics(m, r, hot):
    t = r["t"]
    beta = m.beta
    ratio = hot["hot_channel"]["dT_ratio_to_core"]
    T_hot = r["T_in"] + ratio * (r["T_out"] - r["T_in"])          # hot-channel outlet, quasi-steady
    p_rel = r["p"] / r["p"][0]
    # rebound (return to power) is judged while p > 1e-8 P0; below that the solver's absolute tolerance (1e-16)
    # makes p jitter
    live = p_rel > 1e-8
    rebound = float(np.max(p_rel[live] / np.minimum.accumulate(p_rel[live])))
    t_sat_core = r["t_saturation"]

    def T_hot_at(tt):                # continuous hot-channel outlet from the dense solution
        v = m.at(r, tt)
        return v["T_in"] + ratio * (v["T_out"] - v["T_in"])
    if T_hot[0] >= m.Tsat:          # hot channel starts above T_sat: when does it drop below, and come back?
        under = np.nonzero(T_hot < m.Tsat)[0]
        if len(under):
            j = under[0]
            t_hot_below = float(brentq(lambda tt: T_hot_at(tt) - m.Tsat, t[j - 1], t[j], xtol=1e-6))
            t_sat_hot = first_crossing(t[j:], T_hot[j:], m.Tsat, T_hot_at)
        else:
            t_hot_below = t_sat_hot = None
    else:
        t_hot_below = 0.0
        t_sat_hot = first_crossing(t, T_hot, m.Tsat, T_hot_at)

    def at(key, tt):
        v = m.at(r, tt)
        return None if v is None else v[key]

    def p_below(level):              # first time the fission power falls below level, from the dense solution
        idx = np.nonzero(r["p"] < level)[0]
        if len(idx) == 0:
            return None
        j = idx[0]
        return float(t[j]) if j == 0 else float(brentq(lambda tt: m.at(r, tt)["p"] - level, t[j - 1], t[j],
                                                       xtol=1e-6))
    # hottest hot-channel outlet, refined on the dense solution around the largest sample
    k = int(np.argmax(T_hot))
    grid = np.linspace(t[max(k - 2, 0)], t[min(k + 2, len(t) - 1)], 801)
    vals = np.array([T_hot_at(g) for g in grid])
    T_hot_max, t_hot_max = float(vals.max()), float(grid[int(np.argmax(vals))])
    v60 = m.at(r, 60.0)
    off = np.nonzero(np.abs(r["T_out"] - r["T_out"][-1]) > 0.1)[0]
    gone = np.nonzero(r["c_rel"].max(axis=0) < 1e-6)[0]
    res = {
        "t_end_s": float(t[-1]),
        "max_reactivity_after_t0_pcm": float(1e5 * r["rho"][1:].max()),
        "max_fission_power_rel": float(p_rel.max()),
        "max_fission_power_rebound": rebound,
        "P_fission_60s_pct": 100 * v60["p"],
        "P_fission_600s_pct": 100 * at("p", 600.0),
        "t_fission_below_1pct_s": p_below(1e-2),
        "t_fission_below_0.1pct_s": p_below(1e-3),
        "T_cool_rise_60s_K": v60["T_c"] - m.Tc0,
        "rho_60s_dollars": v60["rho"] / beta,
        "rho_cool_60s_dollars": (m.rho_cool(v60["T_c"]) - m.rho_cool(m.Tc0)) / beta,
        "rho_fuel_60s_dollars": (m.rho_fuel(v60["T_f"]) - m.rho_fuel(m.Tf0)) / beta,
        "rho_600s_dollars": at("rho", 600.0) / beta,
        "rho_end_dollars": float(r["rho"][-1] / beta),
        "rho_fuel_end_dollars": float(r["rho_f"][-1] / beta), "rho_cool_end_dollars": float(r["rho_c"][-1] / beta),
        "T_fuel_avg_max_K": float(r["T_f"].max()), "t_T_fuel_avg_max_s": float(t[np.argmax(r["T_f"])]),
        "T_fuel_avg_min_K": float(r["T_f"].min()),
        "T_cool_avg_max_K": float(r["T_c"].max()),
        "T_out_max_K": float(r["T_out"].max()), "t_T_out_max_s": float(t[np.argmax(r["T_out"])]),
        "T_out_hot_t0_K": float(T_hot[0]),
        "T_out_hot_max_K": T_hot_max, "t_T_out_hot_max_s": t_hot_max,
        "T_out_hot_max_early_K": float(T_hot[t <= 600.0].max()),
        "margin_to_T_sat_min_K": float(m.Tsat - T_hot_max),
        "T_primary_end_K": float(r["T_c"][-1]), "T_fuel_end_K": float(r["T_f"][-1]),
        "T_out_end_K": float(r["T_out"][-1]), "margin_to_T_sat_end_K": float(m.Tsat - r["T_out"][-1]),
        "t_core_outlet_settled_s": float(t[off[-1] + 1]) if len(off) and off[-1] + 1 < len(t) else None,
        "t_precursors_below_1e-6_s": float(t[gone[0]]) if len(gone) else None,
        "net_heat_to_primary_after_t0_full_power_s": float(r["e_net_s"][-1]),
        "t_hot_channel_below_sat_s": t_hot_below,
        "t_sat_hot_channel_s": t_sat_hot, "t_sat_core_outlet_s": t_sat_core,
        "peak_centerline_K": hot["hot_channel"]["peak_centerline_K"],
        "peak_wall_K": hot["hot_channel"]["peak_wall_K"],
        "hot_channel_outlet_ss_K": hot["hot_channel"]["T_outlet_K"],
        "T_cool_left_fit_range_s": r["t_leaves_cool_fit"],
    }
    lim2 = next(c["limit_K"] for c in INP["criteria"] if c["id"] == "C2")
    res["C1_no_return_to_power"] = bool(res["max_reactivity_after_t0_pcm"] <= 0.0 and
                                        res["max_fission_power_rel"] <= 1.0 + 1e-9 and rebound <= 1.0 + 1e-6)
    res["C2_fuel_below_melting"] = bool(res["peak_centerline_K"] < lim2)
    res["C3_below_saturation_at_t0"] = bool(res["T_out_hot_t0_K"] < m.Tsat)
    return res, T_hot


def run_all():
    hot_cache, out = {}, {}
    for name, (label, mkw, ukw) in CASES.items():
        m = pk.Model(**mkw)
        pk.ulohs(m)
        r = m.run(TEND)
        key = (m.Tin0, m.Tout0)
        if key not in hot_cache:
            hot_cache[key] = hc.run_check(INP, T_in=m.Tin0, T_out=m.Tout0)
        res, T_hot = metrics(m, r, hot_cache[key])
        out[name] = {"label": label, "model": m, "r": r, "T_hot": T_hot, "metrics": res}
        tsc = res["t_sat_core_outlet_s"]
        tsc_txt = "-" if tsc is None else f"{tsc / 3600:5.1f} h"     # built outside the f-string: Python < 3.12
        print(f"{name:8s} {label:46s} C1 {res['C1_no_return_to_power']!s:5s} "
              f"max rho {res['max_reactivity_after_t0_pcm']:9.3f} pcm  fission@60s {res['P_fission_60s_pct']:5.1f}%  "
              f"hot ch. max {res['T_out_hot_max_K']:6.1f} K  end {res['T_primary_end_K']:6.1f} K  "
              f"core T_sat {tsc_txt}")
    return out, hot_cache


def table(out):
    base = out["base"]["metrics"]
    cols = [("Case", None), ("Fission power at 60 s (% P0)", "P_fission_60s_pct"),
            ("Fission < 1% P0 (s)", "t_fission_below_1pct_s"),
            ("rho(t) > 0 after t = 0?", "max_reactivity_after_t0_pcm"),
            ("Peak avg fuel T (K)", "T_fuel_avg_max_K"), ("Peak centerline T (K)", "peak_centerline_K"),
            ("Peak hot-channel outlet (K)", "T_out_hot_max_K"), ("Min margin to T_sat (K)", "margin_to_T_sat_min_K"),
            ("Final primary water T (K)", "T_primary_end_K"), ("Change vs baseline (K)", "delta_end")]
    rows = []
    for name, c in out.items():
        mt = c["metrics"]
        row = [c["label"]]
        sat = mt["t_sat_core_outlet_s"] is not None
        for _, k in cols[1:]:
            if k == "delta_end":
                row.append("n/a" if sat else f"{mt['T_primary_end_K'] - base['T_primary_end_K']:+.2f}")
            elif k == "T_primary_end_K":
                row.append("saturates" if sat else f"{mt[k]:.2f}")
            elif k == "max_reactivity_after_t0_pcm":
                row.append("no" if mt[k] <= 0.0 else f"yes, {mt[k]:.2f} pcm")
            elif k == "t_fission_below_1pct_s":
                row.append("n/a" if mt[k] is None else f"{mt[k]:.0f}")
            else:
                row.append(f"{mt[k]:.1f}")
        rows.append(row)
    hdr = [c[0] for c in cols]
    with open(os.path.join(OUT, "ulohs_sensitivity.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(hdr); w.writerows(rows)
    md = ["| " + " | ".join(hdr) + " |", "|" + "|".join("---" for _ in hdr) + "|"]
    md += ["| " + " | ".join(r) + " |" for r in rows]
    open(os.path.join(OUT, "ulohs_sensitivity.md"), "w", encoding="utf-8").write("\n".join(md) + "\n")
    return hdr, rows


def figures(out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 15, "axes.labelsize": 17, "axes.titlesize": 16, "legend.fontsize": 13,
                         "xtick.labelsize": 15, "ytick.labelsize": 15, "lines.linewidth": 2.4})
    b = out["base"]
    m, r = b["model"], b["r"]
    t = np.maximum(r["t"], 1e-3)
    sub = f"ULOHS, no scram\n10 t primary, inlet/outlet {m.Tin0:.0f}/{m.Tout0:.0f} K"

    def finish(fig, ax, name, ylabel, title, log_y=False, legend_loc="best", t_max=None):
        ax.set_xscale("log"); ax.set_xlim(1e-2, (t_max or t[-1]) * 1.2)
        if log_y:
            ax.set_yscale("log")
        ax.set_xlabel("time after loss of heat sink, t (s)"); ax.set_ylabel(ylabel)
        ax.set_title(title); ax.grid(alpha=0.3, which="both"); ax.legend(loc=legend_loc)
        fig.tight_layout(); fig.savefig(os.path.join(OUT, name), dpi=200); plt.close(fig)

    fig, ax = plt.subplots(figsize=(9, 6))
    ax.plot(t, r["p"], label="fission power, P(t)/P$_0$")
    ax.set_ylim(1e-8, 2)
    finish(fig, ax, "ulohs_power.png", "power / initial power (-)", f"Power, {sub}", log_y=True,
           legend_loc="lower left", t_max=T_FIG)

    fig, ax = plt.subplots(figsize=(9, 6))
    styles = ["-", "-", "--", "-.", ":", (0, (5, 1, 1, 1))]
    for i in range(6):
        ax.plot(t, r["c_rel"][i], ls=styles[i], label=f"group {i + 1}: $\\lambda$ = {m.lam[i]:.4g} s$^{{-1}}$")
    ax.set_ylim(1e-8, 2)
    finish(fig, ax, "ulohs_precursors.png", "precursor concentration, $C_i(t)/C_i(0)$ (-)",
           f"Delayed-neutron precursors, {sub}", log_y=True, legend_loc="lower left", t_max=T_FIG)

    fig, ax = plt.subplots(figsize=(9, 6))
    ax.plot(t, r["T_f"], label="fuel, average")
    ax.plot(t, b["T_hot"], label="hot-channel outlet")
    ax.plot(t, r["T_out"], label="core outlet, average")
    ax.plot(t, r["T_c"], label="core coolant, average")
    ax.plot(t, r["T_in"], label="core inlet")
    ax.axhline(m.Tsat, color="k", ls="-.", lw=1.5)
    ax.text(1.2e-2, m.Tsat + 4.0, f"$T_{{sat}}$ = {m.Tsat:.1f} K at 15.5 MPa", fontsize=13)
    ax.set_ylim(535, max(660.0, float(r["T_f"].max()) + 20.0))
    finish(fig, ax, "ulohs_temperatures.png", "temperature (K)", f"Temperatures, {sub}", legend_loc="upper right",
           t_max=T_FIG)

    fig, ax = plt.subplots(figsize=(9, 6))
    ax.plot(t, r["rho"] / m.beta, label="total, $\\rho(t)$")
    ax.plot(t, r["rho_c"] / m.beta, ls="--", label="coolant feedback")
    ax.plot(t, r["rho_f"] / m.beta, ls=":", label="fuel (Doppler) feedback")
    finish(fig, ax, "ulohs_reactivity.png", "reactivity (\\$)", f"Reactivity, {sub}", legend_loc="lower left",
           t_max=T_FIG)

    fig, ax = plt.subplots(figsize=(9, 6))
    for name in ("inv2", "inv5", "base", "inv20"):
        c = out[name]
        tt = np.maximum(c["r"]["t"], 1e-3)
        lab = f"{c['model'].pl['primary_inventory_kg'] / 1e3:g} t"
        l, = ax.plot(tt, c["T_hot"], label=f"{lab}: hot channel")
        ax.plot(tt, c["r"]["T_out"], ls="--", color=l.get_color())
    ax.axhline(m.Tsat, color="k", ls="-.", lw=1.5)
    ax.set_ylim(550, 625)
    ax.text(1.2e-2, m.Tsat + 1.0, "$T_{sat}$", fontsize=13)
    finish(fig, ax, "ulohs_inventory.png", "outlet temperature (K)",
           "Outlet temperature vs primary inventory\nsolid: hot channel, dashed: core average", legend_loc="lower left",
           t_max=T_FIG)


def main():
    os.makedirs(OUT, exist_ok=True)
    out, hot_cache = run_all()
    hdr, rows = table(out)
    figures(out)
    base_hot = hot_cache[(out["base"]["model"].Tin0, out["base"]["model"].Tout0)]
    json.dump(base_hot, open(os.path.join(OUT, "hot_channel.json"), "w"), indent=2)
    hc.plot_profile(base_hot, os.path.join(OUT, "hot_channel_profile.png"))
    alt_hot = hot_cache.setdefault((545.0, 585.0), hc.run_check(INP, T_in=545.0, T_out=585.0))
    hc.plot_profile(alt_hot, os.path.join(OUT, "hot_channel_profile_545_585K.png"))
    # steady-state hot channel for three core temperature rises (same 565 K average, so the OpenMC state holds)
    opts, md = {}, ["| Core dT (inlet/outlet) | Core flow (kg/s) | Hot-channel outlet (K) | Margin to T_sat (K) | "
                    "Peak wall, single phase (K) | Nucleate boiling on hot pin (z, cm) | Peak centerline (K) |",
                    "|---|---|---|---|---|---|---|"]
    for lab, (ti, to) in DT_OPTIONS.items():
        h = hot_cache.get((ti, to)) or hc.run_check(INP, T_in=ti, T_out=to)
        hh = h["hot_channel"]
        opts[lab] = {k: h[k] for k in ("inputs", "hot_channel", "average_pin")}
        nb = hh["nucleate_boiling_z_cm"]
        md.append(f"| {lab} | {h['inputs']['core_flow_kg_s']:.0f} | {hh['T_outlet_K']:.1f} | "
                  f"{hh['margin_to_T_sat_K']:+.1f} | {hh['peak_wall_single_phase_K']:.0f} | "
                  f"{'none' if nb is None else f'{nb[0]:.0f} to {nb[1]:.0f}'} | {hh['peak_centerline_K']:.0f} |")
    open(os.path.join(OUT, "hot_channel_options.md"), "w", encoding="utf-8").write("\n".join(md) + "\n")
    print("\n".join(md))
    report = {"scenario": INP["scenario"], "criteria": INP["criteria"], "hot_channel_options": opts,
              "sigma_used": {"beta_rel": S_BETA, "Lambda_rel": S_LAM, "fuel_feedback_rel": S_FUEL,
                             "coolant_feedback_rel": S_COOL},
              "hot_channel_baseline": {k: base_hot[k] for k in ("inputs", "hot_channel", "average_pin")},
              "hot_channel_545_585K": {k: alt_hot[k] for k in ("inputs", "hot_channel", "average_pin")},
              "cases": {n: {"label": c["label"], "plant": c["model"].describe(), "metrics": c["metrics"]}
                        for n, c in out.items()}}
    json.dump(report, open(os.path.join(OUT, "ulohs_analysis.json"), "w"), indent=2)
    print("\n".join(" | ".join(r) for r in [hdr] + rows))


if __name__ == "__main__":
    main()
