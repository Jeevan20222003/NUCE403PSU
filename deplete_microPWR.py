"""
NUCE 403 micro-PWR depletion: letdown curve at HFP, all rods out, 20 MWth.

Usage: python deplete_microPWR.py --enr 12.0 --chain ~/nuclear_data/chain_endfb80_pwr.xml
Needs the depletion chain file from https://openmc.org/data/ (Depletion Chains section).

First iteration: the whole core's fuel is one depletable material (no spatial burnup).
Output: depletion_results.h5 and letdown.csv (days, EFPY, k, sigma).
"""
import argparse
import numpy as np
import openmc
import openmc.deplete
from openmc_microPWR import build_model

# macOS starts worker processes with 'spawn', which re-imports this unguarded script in every
# worker and relaunches the whole run. One depletable material needs no pool, so solve in-process.
openmc.deplete.pool.USE_MULTIPROCESSING = False

ap = argparse.ArgumentParser()
ap.add_argument("--enr", type=float, required=True)
ap.add_argument("--chain", required=True)
ap.add_argument("--power", type=float, default=20e6)   # W thermal
ap.add_argument("--years", type=float, default=10.0)
a = ap.parse_args()

model = build_model("HFP", "ACO", a.enr, particles=10000, inactive=50, batches=150)

op = openmc.deplete.CoupledOperator(model, chain_file=a.chain,
                                    normalization_mode="energy-deposition")

# short steps first to resolve Xe-135 / Sm-149 buildup, then ~6-month steps
steps = [0.5, 1.5, 3, 5, 10, 10, 30, 30]
while sum(steps) < a.years * 365.25:
    steps.append(182.625)
integrator = openmc.deplete.CECMIntegrator(op, steps, power=a.power, timestep_units="d")
integrator.integrate()

res = openmc.deplete.Results("depletion_results.h5")
t, k = res.get_keff()                          # t in seconds, k[:,0]=mean, k[:,1]=sigma
days = t / 86400.0
np.savetxt("letdown.csv", np.column_stack([days, days / 365.25, k[:, 0], k[:, 1]]),
           delimiter=",", header="days,EFPY,k,sigma", comments="")
crit = days[k[:, 0] >= 1.0]
print(f"Last step with k >= 1: {crit.max() / 365.25:.2f} EFPY" if len(crit) else "Never critical")
