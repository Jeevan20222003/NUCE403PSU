# OpenMC runs behind the point-kinetics inputs (HFP 900 K, two-bank control)

These are the runs that `../pk_inputs.json` and `../results/hot_channel.json` cite as
`openmc-work/hfp900`. They are copied here so every number in report Section 5 traces to the repo.
Statepoints (`*.h5`) and the large `tallies.out` files are not included.

| File / folder | Contents |
|---|---|
| `run_hfp900.py` | Driver (run in `openmc/openmc:v0.15.3` with the repo mounted at `/repo`): rods-out check, holding-bank screen, regulating-bank critical search, final critical run with IFP kinetics and pin powers, feedback runs |
| `run_fuel560.py` | Extra fuel-temperature point at 560 K |
| `fit_hfp900.py` | Fits the Doppler and coolant feedback and writes kinetics/feedback into `../pk_inputs.json` |
| `critical_state.py` → `critical_state.json` | Critical depth, k, bank worths, differential worth, beta_eff, Lambda (report Section 5.2) |
| `summary.json`, `pk_feedback_900.json`, `progress.log` | Run summary, fitted feedback, run log |
| `check_HFP_ACO/`, `screen_*/`, `search_*/` | 20,000 x 250 runs: rods-out check, holding-bank screen, critical search |
| `final_critical/` | 100,000 x 300 critical run: `result.json` (k, beta_i, Lambda) and `pin_power.npz` (hot-channel peaking) |
| `fuel_*/`, `cool_*/` | 100,000 x 300 feedback runs, one temperature changed at a time |

Each run folder keeps its `model.xml` and `result.json`.
