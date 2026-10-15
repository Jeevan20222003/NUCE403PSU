"""Phase A: collect sweep/enr*_*/keff.json -> sweep.csv, sweep.png, and E* (CZP ACI k = 0.98)."""
import glob, json, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

rows = sorted((json.load(open(f)) for f in glob.glob("sweep/enr*_*/keff.json")),
              key=lambda r: (r["enr"], r["rods"]))
with open("sweep.csv", "w") as f:
    f.write("enr,rods,k,sigma\n")
    for r in rows:
        f.write(f"{r['enr']},{r['rods']},{r['k']:.5f},{r['sigma']:.5f}\n")

fig, ax = plt.subplots(figsize=(7, 4.5))
for rods, c in [("ACO", "tab:blue"), ("ACI", "tab:red")]:
    d = [r for r in rows if r["rods"] == rods]
    ax.errorbar([r["enr"] for r in d], [r["k"] for r in d], yerr=[r["sigma"] for r in d],
                marker="o", ms=4, capsize=3, color=c, label=f"CZP {rods}")
ax.axhline(1.00, color="k", ls="--", lw=1, label="k = 1.00")
ax.axhline(0.98, color="gray", ls=":", lw=1.2, label="k = 0.98")
ax.set_xlabel("Enrichment (wt% U-235)"); ax.set_ylabel("k_eff"); ax.grid(alpha=0.3); ax.legend()
ax.set_title("CZP enrichment sweep (error bars are 1 sigma)")
fig.tight_layout(); fig.savefig("sweep.png", dpi=200)

aci = [r for r in rows if r["rods"] == "ACI"]
e = np.array([r["enr"] for r in aci]); k = np.array([r["k"] for r in aci])
print(open("sweep.csv").read())
if k.min() > 0.98:
    print("CZP ACI k > 0.98 at every swept enrichment: no crossing in range")
elif k.max() < 0.98:
    print("CZP ACI k < 0.98 at every swept enrichment: no crossing in range")
else:
    i = int(np.where((k[:-1] <= 0.98) & (k[1:] > 0.98))[0][0])
    ex = e[i] + (0.98 - k[i]) * (e[i + 1] - e[i]) / (k[i + 1] - k[i])
    print(f"crossing between {e[i]} and {e[i+1]} wt%: k=0.98 at {ex:.4f} wt% -> E* = {math.floor(ex / 0.25) * 0.25:.2f}")
