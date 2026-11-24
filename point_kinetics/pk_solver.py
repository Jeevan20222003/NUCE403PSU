"""Six-group point kinetics with lumped thermal hydraulics for the NUCE 403 micro-PWR.

Neutronics (Dynamics slide 17), p = fission power / P0, c_i in the same units:
    dp/dt   = (rho - beta) / Lambda * p + sum_i lambda_i c_i
    dc_i/dt = beta_i / Lambda * p - lambda_i c_i              (steady state c_i = beta_i p / (Lambda lambda_i))
Reactivity, relative to the HFP critical operating point (fuel 650 K, core coolant 565 K):
    rho = rho_f(T_f) + rho_c(T_c) + rho_ext(t)
    fitted (default): rho_f = A (sqrt(T_f) - sqrt(650))          Doppler form, OpenMC fit
                      rho_c = g1 y + g2 y^2, y = rho_w(T_c) - 0.7427 g/cm3   (IAPWS-IF97 density)
    linear:           rho_f = a_f (T_f - 650), rho_c = a_c (T_c - 565)   (slide 17 form, constant coefficients)
Thermal hydraulics, three lumped nodes at constant system pressure:
    fuel:          M_f c_f(T_f)  dT_f/dt  = P_heat - (T_f - T_c) / R_f
    core coolant:  M_cc c_p(T_c) dT_c/dt  = (T_f - T_c) / R_f - 2 W c_p(T_c) (T_c - T_in)    T_out = 2 T_c - T_in
    rest of loop:  M_L c_p(T_in) dT_in/dt = 2 W c_p(T_c) (T_c - T_in) - Q_sink(t)          (well mixed, returns at T_in)
    R_f and W are set so the initial state is steady at P0.
Decay heat: exponential groups fitted to Way-Wigner, 0.0622 P0 [t^-0.2 - (t + T_op)^-0.2]:
    dd_j/dt = lambda_j (a_j p - d_j),   P_heat / P0 = (1 - sum_j a_j) p + sum_j d_j

Usage:
    python pk_solver.py ulohs [--inventory-t 2 5 10 20] [--tend 21600] [--feedback fitted|linear]
    python pk_solver.py step --rho-dollars 0.5 --tend 60          (sink held at P0)
    python pk_solver.py ramp --rho-dollars 1.0 --ramp-s 10 --tend 60
Writes <out>.json and <out>.png (default results/<scenario>).
"""
import argparse
import json
import os

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import nnls

HERE = os.path.dirname(os.path.abspath(__file__))
INPUTS = os.path.join(HERE, "pk_inputs.json")

# ------------------------------------------------------------------ water: IAPWS-IF97 region 1 and region 4
_IF97 = [(0, -2, 0.14632971213167), (0, -1, -0.84548187169114), (0, 0, -3.756360367204), (0, 1, 3.3855169168385),
         (0, 2, -0.95791963387872), (0, 3, 0.15772038513228), (0, 4, -0.016616417199501),
         (0, 5, 0.81214629983568e-3), (1, -9, 0.28319080123804e-3), (1, -7, -0.60706301565874e-3),
         (1, -1, -0.018990068218419), (1, 0, -0.032529748770505), (1, 1, -0.021841717175414),
         (1, 3, -0.5283835796993e-4), (2, -3, -0.47184321073267e-3), (2, 0, -0.30001780793026e-3),
         (2, 1, 0.47661393906987e-4), (2, 3, -0.44141845330846e-5), (2, 17, -0.72694996297594e-15),
         (3, -4, -0.31679644845054e-4), (3, 0, -0.28270797985312e-5), (3, 6, -0.85205128120103e-9),
         (4, -5, -0.22425281908e-5), (4, -2, -0.65171222895601e-6), (4, 10, -0.14341729937924e-12),
         (5, -8, -0.40516996860117e-6), (8, -11, -0.12734301741641e-8), (8, -6, -0.17424871230634e-9),
         (21, -29, -0.68762131295531e-18), (23, -31, 0.14478307828521e-19), (29, -38, 0.26335781662795e-22),
         (30, -39, -0.11947622640071e-22), (31, -40, 0.18228094581404e-23), (32, -41, -0.93537087292458e-25)]
_I = np.array([r[0] for r in _IF97], float)
_J = np.array([r[1] for r in _IF97], float)
_N = np.array([r[2] for r in _IF97])
R_WATER = 0.461526  # kJ/kg/K


def water(T, p_MPa):
    """Compressed-liquid density (kg/m3) and isobaric heat capacity (J/kg/K), IAPWS-IF97 region 1."""
    pi, tau = p_MPa / 16.53, 1386.0 / T
    a, b = 7.1 - pi, tau - 1.222
    g_pi = np.sum(-_N * _I * a ** (_I - 1) * b ** _J)
    g_tt = np.sum(_N * a ** _I * _J * (_J - 1) * b ** (_J - 2))
    rho = 1.0 / (R_WATER * T / (p_MPa * 1e3) * pi * g_pi)
    cp = -R_WATER * tau ** 2 * g_tt * 1e3
    return rho, cp


def t_sat(p_MPa):
    """Saturation temperature (K), IAPWS-IF97 region 4 backward equation."""
    n = [0.11670521452767e4, -0.72421316703206e6, -0.17073846940092e2, 0.12020824702470e5, -0.32325550322333e7,
         0.14915108613530e2, -0.48232657361591e4, 0.40511340542057e6, -0.23855557567849, 0.65017534844798e3]
    beta = p_MPa ** 0.25
    E = beta ** 2 + n[2] * beta + n[5]
    F = n[0] * beta ** 2 + n[3] * beta + n[6]
    G = n[1] * beta ** 2 + n[4] * beta + n[7]
    D = 2 * G / (-F - np.sqrt(F ** 2 - 4 * E * G))
    return 0.5 * (n[9] + D - np.sqrt((n[9] + D) ** 2 - 4 * (n[8] + n[9] * D)))


def cp_uo2(T):
    """UO2 heat capacity (J/kg/K), Fink, J. Nucl. Mater. 279 (2000) 1-18."""
    x = 548.68 / T
    return (302.27 * x ** 2 * np.exp(x) / (np.exp(x) - 1) ** 2 + 2 * 8.463e-3 * T
            + 8.741e7 * 18531.7 * np.exp(-18531.7 / T) / T ** 2)


# ------------------------------------------------------------------ decay heat groups
def decay_heat_groups(n=14):
    """Exponential groups a_j exp(-lambda_j t) fitted (relative least squares) to 0.0622 t^-0.2, 1 s to 3e8 s."""
    lam = np.logspace(-9.5, 0.0, n)
    t = np.logspace(0.0, 8.5, 600)
    f = 0.0622 * t ** -0.2
    a, _ = nnls(np.exp(-np.outer(t, lam)) / f[:, None], np.ones_like(t))
    keep = a > 0
    return lam[keep], a[keep]


def way_wigner(t, t_op=np.inf):
    return 0.0622 * (t ** -0.2 - (0.0 if np.isinf(t_op) else (t + t_op) ** -0.2))


# ------------------------------------------------------------------ model
class Model:
    def __init__(self, inputs=None, feedback="fitted", decay_heat=True, t_op_s=np.inf, **plant):
        inp = json.load(open(inputs or INPUTS))
        k, fb = inp["kinetics"], inp["feedback"]
        pl = {kk: v for kk, v in inp["plant"].items() if not kk.endswith("note") and kk != "PLACEHOLDER"}
        pl.update({kk: v for kk, v in plant.items() if v is not None})
        self.inp, self.pl = inp, pl
        self.beta_i = np.array(k["beta_i"])
        self.beta = self.beta_i.sum()
        self.lam = np.array(k["lambda_i_per_s"])
        self.Lam = k["Lambda_s"]
        self.fb, self.feedback = fb, feedback
        if feedback not in ("fitted", "linear", "none"):
            raise ValueError("feedback must be fitted, linear or none")

        self.P0, self.p_sys = pl["P0_W"], pl["pressure_MPa"]
        self.Tf0 = pl["T_fuel_avg_K"]
        self.Tin0, self.Tout0 = pl["T_in_K"], pl["T_out_K"]
        self.Tc0 = 0.5 * (self.Tin0 + self.Tout0)
        self.Tsat = t_sat(self.p_sys)
        if not self.Tc0 < self.Tf0 or not self.Tout0 < self.Tsat:
            raise ValueError("need T_c0 < T_f0 and T_out < T_sat")
        self.rho_w0 = water(self.Tc0, self.p_sys)[0] / 1e3
        cpc0 = water(self.Tc0, self.p_sys)[1]
        self.Rf = (self.Tf0 - self.Tc0) / self.P0                       # K/W
        self.W = self.P0 / (2 * cpc0 * (self.Tc0 - self.Tin0))         # kg/s
        self.Mf = pl["fuel_mass_kg"]
        self.Mcc = pl["core_flow_area_cm2"] * pl["core_height_cm"] * self.rho_w0 / 1e3   # kg
        self.ML = pl["primary_inventory_kg"] - self.Mcc
        if self.ML <= 0:
            raise ValueError("primary inventory must exceed the core coolant mass")

        if decay_heat:
            self.lam_d, self.a_d = decay_heat_groups()
        else:
            self.lam_d, self.a_d = np.zeros(0), np.zeros(0)
        self.fd = self.a_d.sum()
        self.t_op = t_op_s
        d0 = self.a_d * (1.0 if np.isinf(t_op_s) else 1 - np.exp(-self.lam_d * t_op_s))
        self.p0 = (1.0 - d0.sum()) / (1.0 - self.fd)                  # P_heat(0) = P0 exactly
        self.y0 = np.r_[self.p0, self.beta_i * self.p0 / (self.Lam * self.lam),
                        self.Tf0, self.Tc0, self.Tin0, 0.0, d0]
        self.rho_ext = lambda t: 0.0
        self.q_sink = lambda t: self.P0

    # reactivity (absolute, not pcm)
    def rho_fuel(self, Tf):
        if self.feedback == "fitted":
            return 1e-5 * self.fb["fuel_A_pcm_per_sqrtK"] * (np.sqrt(Tf) - np.sqrt(self.fb["T_fuel_ref_K"]))
        if self.feedback == "linear":
            return 1e-5 * self.fb["alpha_fuel_linear_pcm_per_K"] * (Tf - self.fb["T_fuel_ref_K"])
        return 0.0

    def rho_cool(self, Tc):
        if self.feedback == "fitted":
            y = water(Tc, self.p_sys)[0] / 1e3 - self.fb["rho_water_ref_gcc"]
            return 1e-5 * (self.fb["cool_g1_pcm_per_gcc"] * y + self.fb["cool_g2_pcm_per_gcc2"] * y * y)
        if self.feedback == "linear":
            return 1e-5 * self.fb["alpha_cool_linear_pcm_per_K"] * (Tc - self.fb["T_cool_ref_K"])
        return 0.0

    def rho_offset(self):
        """Reactivity of the initial state; nonzero only if the plant temperatures differ from the OpenMC reference."""
        return self.rho_fuel(self.Tf0) + self.rho_cool(self.Tc0)

    def rhs(self, t, y):
        p, c = y[0], y[1:7]
        Tf, Tc, Ti = y[7], y[8], y[9]
        d = y[11:]
        rho = self.rho_fuel(Tf) + self.rho_cool(Tc) - self.rho_off + self.rho_ext(t)
        P_heat = self.P0 * ((1 - self.fd) * p + d.sum())
        q = (Tf - Tc) / self.Rf
        cpc = water(Tc, self.p_sys)[1]
        trans = 2 * self.W * cpc * (Tc - Ti)
        sink = self.q_sink(t)
        return np.r_[(rho - self.beta) / self.Lam * p + self.lam @ c,
                     self.beta_i / self.Lam * p - self.lam * c,
                     (P_heat - q) / (self.Mf * cp_uo2(Tf)),
                     (q - trans) / (self.Mcc * cpc),
                     (trans - sink) / (self.ML * water(Ti, self.p_sys)[1]),
                     (P_heat - sink) / self.P0,
                     self.lam_d * (self.a_d * p - d)]

    def run(self, tend, rtol=1e-8, max_step=np.inf, t_eval=None, stop_at_saturation=True):
        self.rho_off = self.rho_offset()
        # absolute tolerances: neutronics far below any power of interest (deep subcritical decay to ~1e-12 P0),
        # temperatures 1e-8 K, energy 1e-8 full-power seconds, decay heat 1e-12 P0
        atol = np.r_[1e-16 * np.maximum(np.abs(self.y0[:7]), 1.0), np.full(3, 1e-8), 1e-8,
                     np.full(len(self.a_d), 1e-12)]

        def sat(t, y):
            return 2 * y[8] - y[9] - self.Tsat
        sat.terminal, sat.direction = stop_at_saturation, 1

        def fit_edge(t, y):
            return y[8] - self.fb["cool_valid_K"][1]
        fit_edge.terminal, fit_edge.direction = False, 1

        sol = solve_ivp(self.rhs, (0.0, tend), self.y0, method="Radau", rtol=rtol, atol=atol,
                        max_step=max_step, t_eval=t_eval, events=[sat, fit_edge], dense_output=t_eval is None)
        if sol.status < 0:
            raise RuntimeError(sol.message)
        return self.unpack(sol)

    def unpack(self, sol):
        y = sol.y
        p, Tf, Tc, Ti = y[0], y[7], y[8], y[9]
        d = y[11:]
        rf = np.array([self.rho_fuel(v) for v in Tf]) - self.rho_fuel(self.Tf0)
        rc = np.array([self.rho_cool(v) for v in Tc]) - self.rho_cool(self.Tc0)
        re = np.array([self.rho_ext(t) for t in sol.t])
        return {"t": sol.t, "p": p,
                "P_heat_rel": (1 - self.fd) * p + d.sum(axis=0), "P_decay_rel": d.sum(axis=0),
                "T_f": Tf, "T_c": Tc, "T_in": Ti, "T_out": 2 * Tc - Ti, "e_net_s": y[10],
                "rho_f": rf, "rho_c": rc, "rho_ext": re, "rho": rf + rc + re,
                "t_saturation": float(sol.t_events[0][0]) if len(sol.t_events[0]) else None,
                "t_leaves_cool_fit": float(sol.t_events[1][0]) if len(sol.t_events[1]) else None,
                "sol": sol}

    def describe(self):
        return {"P0_MW": self.P0 / 1e6, "pressure_MPa": self.p_sys, "T_sat_K": self.Tsat,
                "T_f0_K": self.Tf0, "T_in0_K": self.Tin0, "T_out0_K": self.Tout0, "T_c0_K": self.Tc0,
                "core_flow_kg_s": self.W, "R_f_K_per_MW": self.Rf * 1e6,
                "fuel_time_constant_s": self.Mf * cp_uo2(self.Tf0) * self.Rf,
                "M_fuel_kg": self.Mf, "M_core_coolant_kg": self.Mcc, "M_loop_kg": self.ML,
                "core_transit_s": self.Mcc / self.W, "loop_transit_s": self.ML / self.W,
                "beta_eff": self.beta, "Lambda_s": self.Lam, "feedback": self.feedback,
                "decay_heat_groups": len(self.a_d), "decay_heat_fraction_at_power": self.fd,
                "operating_time_s": None if np.isinf(self.t_op) else self.t_op,
                "initial_reactivity_offset_pcm": 1e5 * self.rho_offset()}


# ------------------------------------------------------------------ scenarios and reporting
def ulohs(model, sink_ramp_s=0.0):
    """Unprotected loss of heat sink: the heat sink goes to zero at t = 0 (linearly over sink_ramp_s)."""
    if sink_ramp_s > 0:
        model.q_sink = lambda t: model.P0 * max(0.0, 1.0 - t / sink_ramp_s)
    else:
        model.q_sink = lambda t: 0.0
    return model


def summarize(model, r):
    t = r["t"]
    beta = model.beta

    def at(x, tt):
        return float(np.interp(tt, t, x)) if tt <= t[-1] else None
    s = {"t_end_s": float(t[-1]),
         "T_fuel_max_K": float(r["T_f"].max()), "T_cool_max_K": float(r["T_c"].max()),
         "T_out_max_K": float(r["T_out"].max()), "T_out_end_K": float(r["T_out"][-1]),
         "rho_min_dollars": float(r["rho"].min() / beta), "rho_max_dollars": float(r["rho"].max() / beta),
         "P_heat_max_rel": float(r["P_heat_rel"].max()),
         "t_saturation_s": r["t_saturation"], "t_cool_leaves_fit_range_s": r["t_leaves_cool_fit"],
         "energy_to_coolant_GJ": float(r["e_net_s"][-1] * model.P0 / 1e9)}
    for tt in (1, 10, 60, 600, 3600):
        s[f"at_{tt}s"] = None if tt > t[-1] else {
            "P_heat_rel": at(r["P_heat_rel"], tt), "p_fission_rel": at(r["p"], tt),
            "T_f_K": at(r["T_f"], tt), "T_c_K": at(r["T_c"], tt), "T_out_K": at(r["T_out"], tt),
            "rho_dollars": at(r["rho"], tt) / beta}
    return s


def plot(cases, path, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(3, 1, figsize=(7.5, 9.5), sharex=True)
    for label, model, r in cases:
        t = np.maximum(r["t"], 1e-3)
        l, = ax[0].plot(t, r["P_heat_rel"], label=f"{label}: heat to fuel")
        ax[0].plot(t, (1 - model.fd) * r["p"], ls=":", color=l.get_color())
        ax[1].plot(t, r["T_out"], color=l.get_color(), label=f"{label}: core outlet")
        ax[1].plot(t, r["T_f"], ls="--", color=l.get_color())
        ax[2].plot(t, r["rho"] / model.beta, color=l.get_color(), label=label)
        ax[2].plot(t, r["rho_c"] / model.beta, ls=":", color=l.get_color())
    m0 = cases[0][1]
    ax[0].set_yscale("log"); ax[0].set_ylabel("power / P0"); ax[0].set_ylim(1e-8, 3.0)
    ax[0].set_title(title + "\nsolid: heat (fission + decay), dotted: prompt fission heat; no external source",
                    fontsize=9)
    ax[1].axhline(m0.Tsat, color="k", lw=0.8, ls="-.")
    ax[1].text(0.01, m0.Tsat, f"T_sat {m0.Tsat:.1f} K", va="bottom", fontsize=8,
               transform=ax[1].get_yaxis_transform())
    ax[1].axhline(m0.fb["cool_valid_K"][1], color="0.5", lw=0.8, ls=":")
    ax[1].text(0.01, m0.fb["cool_valid_K"][1], "coolant feedback fitted to here", va="bottom", fontsize=7,
               color="0.4", transform=ax[1].get_yaxis_transform())
    ax[1].set_ylabel("temperature (K)\nsolid: core outlet, dashed: fuel avg")
    ax[2].set_ylabel("reactivity ($)\nsolid: total, dotted: coolant")
    ax[2].set_xlabel("time (s)"); ax[2].set_xscale("log")
    for a in ax:
        a.grid(alpha=0.3); a.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(path, dpi=180); plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("scenario", choices=["ulohs", "step", "ramp"])
    ap.add_argument("--inventory-t", type=float, nargs="+", default=[None], help="primary inventory (t), one or more")
    ap.add_argument("--t-in", type=float); ap.add_argument("--t-out", type=float)
    ap.add_argument("--feedback", default="fitted", choices=["fitted", "linear", "none"])
    ap.add_argument("--no-decay-heat", action="store_true")
    ap.add_argument("--t-op-years", type=float, default=None, help="operating time before the event (default: infinite)")
    ap.add_argument("--sink-ramp-s", type=float, default=0.0, help="ULOHS: heat sink falls to zero over this time")
    ap.add_argument("--rho-dollars", type=float, default=0.5); ap.add_argument("--ramp-s", type=float, default=10.0)
    ap.add_argument("--tend", type=float, default=None)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    out = a.out or os.path.join(HERE, "results", a.scenario)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    tend = a.tend or (6 * 3600.0 if a.scenario == "ulohs" else 60.0)
    t_op = np.inf if a.t_op_years is None else a.t_op_years * 3.156e7

    cases, report = [], {"scenario": a.scenario, "cases": []}
    for inv in a.inventory_t:
        m = Model(feedback=a.feedback, decay_heat=not a.no_decay_heat, t_op_s=t_op,
                  primary_inventory_kg=None if inv is None else inv * 1e3, T_in_K=a.t_in, T_out_K=a.t_out)
        if a.scenario == "ulohs":
            ulohs(m, a.sink_ramp_s)
        elif a.scenario == "step":
            m.rho_ext = lambda t, r=a.rho_dollars * m.beta: r
        else:
            m.rho_ext = lambda t, r=a.rho_dollars * m.beta, tr=a.ramp_s: r * min(t / tr, 1.0)
        r = m.run(tend)
        label = f"{m.pl['primary_inventory_kg'] / 1e3:g} t"
        cases.append((label, m, r))
        s = summarize(m, r)
        report["cases"].append({"label": label, "plant": m.describe(), "results": s})
        ts = "not reached" if s["t_saturation_s"] is None else f"{s['t_saturation_s']:.0f} s ({s['t_saturation_s'] / 60:.1f} min)"
        print(f"{label:>6s}: T_fuel max {s['T_fuel_max_K']:.1f} K, T_out max {s['T_out_max_K']:.1f} K, "
              f"rho min {s['rho_min_dollars']:.2f} $, core outlet at T_sat: {ts}")
    title = {"ulohs": "ULOHS (no scram)", "step": f"step {a.rho_dollars:+g} $",
             "ramp": f"ramp {a.rho_dollars:+g} $ over {a.ramp_s:g} s"}[a.scenario]
    title += f", feedback {a.feedback}, decay heat {'off' if a.no_decay_heat else 'Way-Wigner'}"
    plot(cases, out + ".png", title)
    json.dump(report, open(out + ".json", "w"), indent=2)
    print(f"wrote {out}.json and {out}.png")


if __name__ == "__main__":
    main()
