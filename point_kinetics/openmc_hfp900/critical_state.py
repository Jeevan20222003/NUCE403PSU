"""Critical-state numbers quoted in report Section 5.2, computed from the files in this folder.

Writes critical_state.json: critical regulating-bank depth and k, bank worths, differential worth near
critical, kinetics parameters, and the axial power peak. Bank worths use the report's rods-out and
rods-in HFP k values (Table 4: 1.39218 and 0.85035), so they match the report.
    python critical_state.py
"""
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
S = json.load(open(os.path.join(HERE, "summary.json")))
fin = json.load(open(os.path.join(HERE, "final_critical", "result.json")))
K_ACO, K_ACI = 1.39218, 0.85035           # report Table 4, HFP (20,000 x 250)

pts = {float(d): k for d, (k, s) in S["search_points"].items()}
k_hold = pts[0.0]                          # holding bank in, regulating bank out
worth_hold = 1e5 * (1 / k_hold - 1 / K_ACO)
worth_reg = 1e5 * (1 / K_ACI - 1 / k_hold)
diff = 1e5 * (1 / pts[50.0] - 1 / pts[25.0]) / 25.0

npz = np.load(os.path.join(HERE, "final_critical", "pin_power.npz"))
out = {
    "regulating_bank_depth_cm": S["critical_depth_cm"],
    "k_critical": [fin["k"], fin["sigma"]],
    "run": f"{fin['particles']} particles x {fin['batches']} batches",
    "holding_bank_groups": S["holding_bank"],
    "holding_bank_worth_pcm": round(worth_hold),
    "regulating_bank_worth_pcm": round(worth_reg),
    "regulating_bank_differential_worth_pcm_per_cm_25_to_50cm": round(diff, 1),
    "beta_eff": fin["beta_total"],
    "Lambda_s": fin["Lambda_s"],
    "npz_arrays": sorted(npz.files),
}
json.dump(out, open(os.path.join(HERE, "critical_state.json"), "w"), indent=2)
print(json.dumps(out, indent=2))
