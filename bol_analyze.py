"""Phase C: BOL statics at E* -> coefficients, rod worth, SDM, entropy check, spectrum.png, assembly_power.png."""
import glob, json, sys
import numpy as np
import openmc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = sys.argv[1]
CASES = ["CZP_ACO", "CZP_ACI", "HFP_ACO", "HFP_ACI", "FUEL_ACO", "MOD_ACO"]
R, spec, powr = {}, {}, {}
for c in CASES:
    with openmc.StatePoint(glob.glob(f"{D}/{c}/statepoint.*.h5")[0]) as s:
        H = np.array(s.entropy); ni = s.n_inactive; act = H[ni:]; sd = act.std(ddof=1)
        slope = np.polyfit(np.arange(act.size), act, 1)[0]
        R[c] = dict(k=s.keff.n, sk=s.keff.s, particles=int(s.n_particles), batches=int(s.n_batches),
                    inactive=int(ni), t=float(s.runtime["total"]),
                    wall=int(open(f"{D}/{c}/wall_seconds.txt").read()),
                    H1=float(H[0]), H_tail=float(H[ni - 10:ni].mean()), H_act=float(act.mean()), H_sd=float(sd),
                    drift=float(slope * act.size),
                    settled=int(next(i for i in range(ni + 1) if np.all(np.abs(H[i:ni] - act.mean()) < 3 * sd)) + 1))
        if c.startswith("HFP"):
            t = s.get_tally(name="fuel flux spectrum")
            e = t.find_filter(openmc.EnergyFilter).values
            spec[c] = (e, t.mean.ravel(), t.std_dev.ravel())
            t = s.get_tally(name="assembly power")
            powr[c] = (t.mean.reshape(5, 5), t.std_dev.reshape(5, 5))   # [iy, ix]

def d(a, b):
    """1/k_a - 1/k_b in pcm, first-order sigma, independent runs."""
    return (1e5 * (1 / R[a]["k"] - 1 / R[b]["k"]),
            1e5 * np.hypot(R[a]["sk"] / R[a]["k"] ** 2, R[b]["sk"] / R[b]["k"] ** 2))

out = {"cases": R}
tot, f, m = d("CZP_ACO", "HFP_ACO"), d("CZP_ACO", "FUEL_ACO"), d("CZP_ACO", "MOD_ACO")
out["alpha_total"] = (tot[0] / 272, tot[1] / 272)
out["alpha_doppler"] = (f[0] / 606.4, f[1] / 606.4)
out["alpha_mod"] = (m[0] / 271.4, m[1] / 271.4)
# residual = 1/k_FUEL + 1/k_MOD - 1/k_CZP - 1/k_HFP : k_CZP enters all three differences, so propagate on the 4 k's directly
sig = lambda c: 1e5 * R[c]["sk"] / R[c]["k"] ** 2
out["residual"] = (tot[0] - f[0] - m[0], float(np.sqrt(sum(sig(c) ** 2 for c in ["CZP_ACO", "HFP_ACO", "FUEL_ACO", "MOD_ACO"]))))
out["drho_total"], out["drho_fuel"], out["drho_mod"] = tot, f, m
out["rw_czp"], out["rw_hfp"] = d("CZP_ACI", "CZP_ACO"), d("HFP_ACI", "HFP_ACO")
out["sdm_czp"] = (1e5 * (1 / R["CZP_ACI"]["k"] - 1), sig("CZP_ACI"))

# (a) flux per unit lethargy in fuel, each normalised to unit total fuel flux
fig, ax = plt.subplots(figsize=(7.5, 4.5))
for c, col in [("HFP_ACO", "tab:blue"), ("HFP_ACI", "tab:red")]:
    e, mean, sdv = spec[c]
    du = np.log(e[1:] / e[:-1])
    ax.step(e[:-1], mean / du / mean.sum(), where="post", color=col, lw=1.1, label=c.replace("_", " "))
    out[f"thermal_frac_{c}"] = float(mean[e[1:] <= 0.625].sum() / mean.sum())
    out[f"spec_maxrelerr_{c}"] = float(np.max(sdv[mean > 0.001 * mean.max()] / mean[mean > 0.001 * mean.max()]))
ax.set_xscale("log"); ax.set_xlabel("Energy (eV)"); ax.set_xlim(1e-3, 2e7)
ax.set_ylabel("Flux per unit lethargy in fuel\n(normalised to unit total fuel flux)")
ax.grid(alpha=0.3, which="both", lw=0.4); ax.legend(); ax.set_title("Fuel flux spectrum, HFP, BOL")
fig.tight_layout(); fig.savefig(f"{D}/spectrum.png", dpi=200)

# (b) assembly power, average 1.0 over the 21 fuelled assemblies, corners blank
fuelled = np.ones((5, 5), bool); fuelled[[0, 0, 4, 4], [0, 4, 0, 4]] = False
fig, axs = plt.subplots(1, 2, figsize=(11, 5))
for ax, c in zip(axs, ["HFP_ACO", "HFP_ACI"]):
    mean, sdv = powr[c]
    norm = mean[fuelled].mean()
    p = np.where(fuelled, mean / norm, np.nan)
    iy, ix = np.unravel_index(np.nanargmax(p), p.shape)
    out[f"power_{c}"] = dict(peak=float(p[iy, ix]), peak_pos=[int(ix), int(iy)],
                             peak_relerr=float(sdv[iy, ix] / mean[iy, ix]), min=float(np.nanmin(p)),
                             corner_frac=float(mean[~fuelled].sum() / mean.sum()),
                             map=[[None if np.isnan(v) else round(float(v), 4) for v in row] for row in p[::-1]])
    im = ax.imshow(p, origin="lower", cmap="viridis", extent=[-2.5, 2.5, -2.5, 2.5])
    for j in range(5):
        for i in range(5):
            if fuelled[j, i]:
                ax.text(i - 2, j - 2, f"{p[j, i]:.3f}", ha="center", va="center", fontsize=10,
                        color="w" if p[j, i] < np.nanmean(p) else "k")
    ax.set_xticks(range(-2, 3)); ax.set_yticks(range(-2, 3))
    ax.set_xlabel("assembly column (x)"); ax.set_ylabel("assembly row (y)")
    ax.set_title(f"{c.replace('_', ' ')}: peak/avg = {p[iy, ix]:.3f} (rel. err. {100 * sdv[iy, ix] / mean[iy, ix]:.2f}%)")
    fig.colorbar(im, ax=ax, fraction=0.046, label="relative assembly power")
fig.tight_layout(); fig.savefig(f"{D}/assembly_power.png", dpi=200)

json.dump(out, open(f"{D}/bol_results.json", "w"), indent=1)
print(json.dumps(out, indent=1))
