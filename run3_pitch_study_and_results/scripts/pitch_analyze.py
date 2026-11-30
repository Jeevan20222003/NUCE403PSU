"""Pitch sweep: collect pitch_sweep/p*_*/keff.json -> pitch_sweep.csv and pitch_sweep.png.

Fuel-to-moderator volume ratio (Vf/Vm):
  pin cell : pi r_fuel^2 / (p^2 - pi r_clad_out^2)
  assembly : 264 fuel pellets / all water in the 17x17 assembly (incl. guide-tube water, rods out)
"""
import glob, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R_F, R_CO = 0.4096, 0.4750           # fuel pellet radius, clad outer radius (cm)
GT_IR, GT_OR = 0.561, 0.602           # guide tube inner/outer radius (cm)
N, N_FUEL, N_GT = 17, 264, 25


def ratios(p):
    vf = np.pi * R_F ** 2
    pin = vf / (p ** 2 - np.pi * R_CO ** 2)
    # guide tubes are clipped by the lattice cell when p/2 < GT_OR
    gt_or = min(GT_OR, p / 2)
    gt_ir = min(GT_IR, p / 2)
    gt_wall = np.pi * (gt_or ** 2 - gt_ir ** 2)
    water = (N * p) ** 2 - N_FUEL * np.pi * R_CO ** 2 - N_GT * gt_wall
    return pin, N_FUEL * vf / water


rows = []
for f in glob.glob("pitch_sweep/p*_*/keff.json"):
    r = json.load(open(f))
    r["fm_pin"], r["fm_asm"] = ratios(r["pitch"])
    rows.append(r)
rows.sort(key=lambda r: (r["state"], r["rods"], r["pitch"]))

with open("pitch_sweep.csv", "w") as f:
    f.write("pitch_cm,Vf_Vm_pincell,Vf_Vm_assembly,state,rods,k,sigma\n")
    for r in rows:
        f.write(f"{r['pitch']:.2f},{r['fm_pin']:.4f},{r['fm_asm']:.4f},{r['state']},{r['rods']},"
                f"{r['k']:.5f},{r['sigma']:.5f}\n")

kinf = json.load(open("pitch_sweep/pincell/kinf.json")) if glob.glob("pitch_sweep/pincell/kinf.json") else []

CASES = [("CZP", "ACO", "tab:blue", "Cold zero power, rods out"),
         ("HFP", "ACO", "tab:orange", "Hot full power, rods out"),
         ("CZP", "ACI", "tab:red", "Cold zero power, rods in")]

fig, axes = plt.subplots(1, 2, figsize=(13, 5.8))
for ax, key, xl in [(axes[0], "fm_pin", "Fuel-to-moderator volume ratio, Vf/Vm (pin cell)"),
                    (axes[1], "pitch", "Pin pitch (cm)")]:
    for s, rd, c, lab in CASES:
        d = [r for r in rows if r["state"] == s and r["rods"] == rd]
        if not d:
            continue
        ax.errorbar([r[key] for r in d], [r["k"] for r in d], yerr=[2 * r["sigma"] for r in d],
                    marker="o", ms=4, capsize=2, color=c, label=lab)
        i = int(np.argmax([r["k"] for r in d]))
        ax.plot(d[i][key], d[i]["k"], "*", ms=13, color=c, mec="k", zorder=5)
    for s, c in [("CZP", "tab:blue"), ("HFP", "tab:orange")]:
        d = sorted((r for r in kinf if r["state"] == s), key=lambda r: r["pitch"])
        if d:
            x = [ratios(r["pitch"])[0] if key == "fm_pin" else r["pitch"] for r in d]
            ax.plot(x, [r["k"] for r in d], ls="--", lw=1.3, color=c, alpha=0.8,
                    label=f"{s} pin cell k_inf (no leakage)")
    ax.axhline(1.0, color="k", ls="--", lw=1, label="k = 1")
    design = ratios(1.26)[0] if key == "fm_pin" else 1.26
    ax.axvline(design, color="gray", ls=":", lw=1.2, label="Design pitch 1.26 cm")
    ax.set_xlabel(xl); ax.set_ylabel("k_eff  (dashed: k_inf)"); ax.grid(alpha=0.3)
axes[0].text(0.98, 0.03, "<- more moderated      less moderated ->", transform=axes[0].transAxes,
             ha="right", fontsize=9, color="dimgray")
h, l = axes[0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=4, fontsize=9, frameon=False)
fig.suptitle("micro-PWR, 13.0 wt% U-235: k_eff vs fuel-to-moderator ratio "
             "(solid = full core k_eff, dashed = pin cell k_inf; star = peak; error bars 2 sigma)", fontsize=11)
fig.tight_layout(rect=(0, 0.1, 1, 1)); fig.savefig("pitch_sweep.png", dpi=200)

print(open("pitch_sweep.csv").read())
for s, rd, _, lab in CASES:
    d = [r for r in rows if r["state"] == s and r["rods"] == rd]
    if d:
        m = max(d, key=lambda r: r["k"])
        print(f"{lab}: peak k = {m['k']:.5f} +/- {m['sigma']:.5f} at pitch {m['pitch']} cm, "
              f"Vf/Vm = {m['fm_pin']:.3f} (pin cell)")
for s in ["CZP", "HFP"]:
    d = [r for r in kinf if r["state"] == s]
    if d:
        m = max(d, key=lambda r: r["k"])
        print(f"{s} pin cell: peak k_inf = {m['k']:.5f} at pitch {m['pitch']} cm, "
              f"Vf/Vm = {ratios(m['pitch'])[0]:.3f}")
