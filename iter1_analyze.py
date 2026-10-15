"""Post-process the four microPWR statepoints: k_eff, alpha_T, rod worth, entropy check."""
import glob, json
import numpy as np
import openmc

out = {}
for case in ["CZP_ACO", "CZP_ACI", "HFP_ACO", "HFP_ACI"]:
    with openmc.StatePoint(glob.glob(f"{case}/statepoint.*.h5")[0]) as s:
        H = np.array(s.entropy)
        ni, nb = s.n_inactive, s.n_batches
        act = H[ni:]
        # last 10 / last 25 inactive batches vs. the active-batch population
        tail10, tail25 = H[ni - 10:ni], H[ni - 25:ni]
        slope, _ = np.polyfit(np.arange(act.size), act, 1)      # drift across active batches
        halves = act[:act.size // 2].mean() - act[act.size // 2:].mean()
        out[case] = dict(
            k=s.keff.n, sk=s.keff.s, particles=int(s.n_particles), batches=int(nb),
            inactive=int(ni), active=int(nb - ni),
            t_total=float(s.runtime["total"]), t_sim=float(s.runtime["simulation"]),
            wall=int(open(f"{case}/wall_seconds.txt").read()),
            H_first=float(H[0]), H_act_mean=float(act.mean()), H_act_std=float(act.std(ddof=1)),
            H_tail10=float(tail10.mean()), H_tail25=float(tail25.mean()),
            z_tail10=float((tail10.mean() - act.mean()) / (act.std(ddof=1) / np.sqrt(10))),
            drift_total=float(slope * act.size), half_diff=float(halves),
            # first batch after which entropy stays within +-3 sigma of the active mean
            settled=int(next(i for i in range(ni + 1) if np.all(np.abs(H[i:ni] - act.mean()) < 3 * act.std(ddof=1))) + 1),
        )
json.dump(out, open("results.json", "w"), indent=1)

def drho(ka, sa, kb, sb):
    """1/ka - 1/kb in pcm with first-order propagated sigma (independent runs)."""
    return 1e5 * (1 / ka - 1 / kb), 1e5 * np.hypot(sa / ka**2, sb / kb**2)

r = out
d, sd = drho(r["CZP_ACO"]["k"], r["CZP_ACO"]["sk"], r["HFP_ACO"]["k"], r["HFP_ACO"]["sk"])
print(f"drho CZP->HFP (ACO) = {d:.1f} +- {sd:.1f} pcm ; alpha_T = {d/272:.3f} +- {sd/272:.3f} pcm/K")
for st in ["CZP", "HFP"]:
    w, sw = drho(r[f"{st}_ACI"]["k"], r[f"{st}_ACI"]["sk"], r[f"{st}_ACO"]["k"], r[f"{st}_ACO"]["sk"])
    print(f"rod worth {st} = {w:.1f} +- {sw:.1f} pcm")
for c, v in r.items():
    print(c, {k: (round(x, 5) if isinstance(x, float) else x) for k, v2 in [(0, 0)] for k, x in v.items()})
