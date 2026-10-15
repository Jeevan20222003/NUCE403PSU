"""Phase B: letdown.png and lifetime (EFPY where HFP ACO k crosses 1.0) from letdown.csv."""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

d = sys.argv[1]
days, efpy, k, s = np.loadtxt(f"{d}/letdown.csv", delimiter=",", skiprows=1, unpack=True)
fig, ax = plt.subplots(figsize=(7, 4.5))
ax.errorbar(efpy, k, yerr=s, marker="o", ms=3, capsize=2, lw=1, label="HFP, ACO, 20 MWth")
ax.axhline(1.0, color="k", ls="--", lw=1, label="k = 1.0")
ax.set_xlabel("EFPY"); ax.set_ylabel("k_eff"); ax.grid(alpha=0.3)
below = np.where(k < 1.0)[0]
if below.size and below[0] > 0:
    i = below[0]
    life = efpy[i - 1] + (1.0 - k[i - 1]) * (efpy[i] - efpy[i - 1]) / (k[i] - k[i - 1])
    # sigma of the crossing from the k uncertainty of the two bracketing points
    slope = (k[i] - k[i - 1]) / (efpy[i] - efpy[i - 1])
    print(f"lifetime = {life:.3f} EFPY (crossing between {efpy[i-1]:.3f} and {efpy[i]:.3f}; "
          f"slope {slope*1e5:.0f} pcm/EFPY; ~+-{max(s[i-1], s[i])/abs(slope):.3f} EFPY from k sigma)")
    ax.axvline(life, color="tab:red", ls=":", lw=1.2, label=f"k = 1 at {life:.2f} EFPY")
elif below.size:
    life = 0.0; print("subcritical at BOL")
else:
    life = None; print(f"k > 1 through {efpy[-1]:.2f} EFPY (k_end = {k[-1]:.5f})")
ax.legend(); ax.set_title(f"Reactivity letdown ({d})")
fig.tight_layout(); fig.savefig(f"{d}/letdown.png", dpi=200)
for row in zip(days, efpy, k, s):
    print("%9.2f d  %6.3f EFPY  k = %.5f +- %.5f" % row)
