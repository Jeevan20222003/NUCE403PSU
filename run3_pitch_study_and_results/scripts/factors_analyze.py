"""Six-factor sweep: pitch_factors/p*_*/keff.json -> six_factors.csv, six_factors.md, six_factors.png."""
import glob, json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def ratios(p):  # (pin-cell Vf/Vm, unused); same pin dimensions as openmc_microPWR.py
    return np.pi * 0.4096 ** 2 / (p ** 2 - np.pi * 0.4750 ** 2), None

rows = [json.load(open(f)) for f in glob.glob("pitch_factors/p*_*/keff.json")]
for r in rows:
    r["fm"] = ratios(r["pitch"])[0]
rows.sort(key=lambda r: (r["state"], r["pitch"]))

COLS = ["eps", "p", "f", "eta", "P_FNL", "P_TNL", "k_inf_4f", "P_NL", "k_6f"]
with open("six_factors.csv", "w") as f:
    f.write("state,pitch_cm,Vf_Vm,k_eff,sigma," + ",".join(COLS) + ",leak_frac\n")
    for r in rows:
        f.write(f"{r['state']},{r['pitch']:.2f},{r['fm']:.4f},{r['k']:.5f},{r['sigma']:.5f},"
                + ",".join(f"{r[c]:.4f}" for c in COLS) + f",{r['leak_frac']:.4f}\n")

with open("six_factors.md", "w") as f:
    for st, name in [("CZP", "Cold zero power (293.6 K, 0.998 g/cc), rods out"),
                     ("HFP", "Hot full power (fuel 900 K, water 565 K, 0.72 g/cc), rods out")]:
        f.write(f"### {name}\n\n| Pitch (cm) | Vf/Vm | k_eff ± 1σ | ε | p | f | η | P_FNL | P_TNL "
                f"| k_inf = εpfη | P_NL | Leakage |\n|" + "---|" * 12 + "\n")
        for r in (x for x in rows if x["state"] == st):
            f.write(f"| {r['pitch']:.2f} | {r['fm']:.3f} | {r['k']:.4f} ± {r['sigma']:.4f} | "
                    f"{r['eps']:.4f} | {r['p']:.4f} | {r['f']:.4f} | {r['eta']:.4f} | "
                    f"{r['P_FNL']:.4f} | {r['P_TNL']:.4f} | {r['k_inf_4f']:.4f} | {r['P_NL']:.4f} | "
                    f"{100 * r['leak_frac']:.1f}% |\n")
        f.write("\n")

fig, axes = plt.subplots(2, 4, figsize=(15, 7), sharex=True)
panels = [("k", "k_eff"), ("k_inf_4f", "k_inf = ε p f η"), ("eps", "ε  fast fission"),
          ("p", "p  resonance escape"), ("f", "f  thermal utilization"), ("eta", "η  reproduction"),
          ("P_FNL", "P_FNL  fast non-leakage"), ("P_TNL", "P_TNL  thermal non-leakage")]
for ax, (key, title) in zip(axes.flat, panels):
    for st, c in [("CZP", "tab:blue"), ("HFP", "tab:orange")]:
        d = [r for r in rows if r["state"] == st]
        ax.plot([r["fm"] for r in d], [r[key] for r in d], "o-", ms=3, color=c, label=st)
    ax.axvline(ratios(1.26)[0], color="gray", ls=":", lw=1)
    ax.set_title(title, fontsize=10); ax.grid(alpha=0.3)
for ax in axes[1]:
    ax.set_xlabel("Vf/Vm (pin cell)")
axes[0, 0].legend(fontsize=9)
fig.suptitle("micro-PWR 13.0 wt%, rods out: six-factor formula vs fuel-to-moderator ratio "
             "(dotted = design pitch 1.26 cm)")
fig.tight_layout(); fig.savefig("six_factors.png", dpi=200)

print(open("six_factors.md").read())
worst = max(abs(r["k_6f"] / r["k"] - 1) for r in rows)
print(f"max |product of six factors / k_eff - 1| = {100 * worst:.2f}%  ({len(rows)} cases)")
