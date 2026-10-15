# NUCE 403 micro-PWR: first-iteration OpenMC results

Model: `openmc_microPWR.py` (unmodified), OpenMC 0.15.3, ENDF/B-VIII.0 HDF5 library, run 2026-10-12.
All uncertainties are 1 sigma. Each case ran in its own subfolder (`CZP_ACO/`, `CZP_ACI/`, `HFP_ACO/`, `HFP_ACI/`).

## k_eff

| State | ACO (rods out) | ACI (rods in) |
|---|---|---|
| CZP (293.6 K fuel and water, 0.998 g/cm3) | 1.52705 ± 0.00046 | 1.03949 ± 0.00046 |
| HFP (900 K fuel, 565 K water, 0.72 g/cm3) | 1.42395 ± 0.00045 | 0.92420 ± 0.00045 |

## Temperature coefficient (ACO)

alpha_T = (1/k_CZP - 1/k_HFP) / (565 - 293)

- 1/k_CZP - 1/k_HFP = -4741.7 ± 29.6 pcm
- **alpha_T = -17.43 ± 0.11 pcm/K**

Sigma is propagated to first order from two independent runs:
sigma = sqrt((sigma_CZP / k_CZP^2)^2 + (sigma_HFP / k_HFP^2)^2) / 272.

This is a lumped CZP-to-HFP coefficient: the fuel goes 293.6 K to 900 K and the water changes both
temperature and density, but the whole reactivity change is divided by the 272 K moderator rise.

## Rod worth

Rod worth = 1/k_ACI - 1/k_ACO

| State | Rod worth (pcm) |
|---|---|
| CZP | 30716 ± 47 |
| HFP | 37974 ± 57 |

## Run parameters and runtime

| Case | Particles/batch | Batches | Inactive | Active | OpenMC elapsed (s) | Wall incl. plot (s) |
|---|---|---|---|---|---|---|
| CZP ACO | 20000 | 250 | 50 | 200 | 58.5 | 61 |
| CZP ACI | 20000 | 250 | 50 | 200 | 55.2 | 57 |
| HFP ACO | 20000 | 250 | 50 | 200 | 73.3 | 76 |
| HFP ACI | 20000 | 250 | 50 | 200 | 65.1 | 67 |

These are the script's full settings. No case came near the 30-minute limit, so particles were not reduced.

## Shannon entropy convergence

Read from `entropy` in each `statepoint.250.h5` (10 x 10 x 10 mesh over the active core).

| Case | H, batch 1 | H, mean of inactive batches 41-50 | H, active mean ± batch std | Stays within 3 std of active mean from batch | Converged before batch 51? |
|---|---|---|---|---|---|
| CZP ACO | 9.662 | 9.4519 | 9.4515 ± 0.0094 | 16 | Yes |
| CZP ACI | 9.648 | 9.4714 | 9.4702 ± 0.0114 | 32 | Yes |
| HFP ACO | 9.664 | 9.5356 | 9.5372 ± 0.0088 | 11 | Yes |
| HFP ACI | 9.647 | 9.5898 | 9.5863 ± 0.0082 | 8 | Yes |

In all four cases the entropy had settled onto its active-batch level before the active batches began,
and a linear fit across the 200 active batches shows no drift larger than the batch-to-batch scatter
(largest total drift 0.006). CZP ACI is the slowest to settle (batch 32), leaving 18 batches of margin.

## Things to know about these numbers

- **The cold core is not shut down by the rods.** k_eff = 1.039 at CZP with all rods in.
- **Excess reactivity is very large.** k_eff = 1.527 at CZP with rods out (about 34 500 pcm).
- **OpenMC warns about the enrichment.** At 19.75 wt% it still assumes U-234/U-235 = 0.008 by mass,
  which it says is only valid at low enrichment. The script was left as is.
- **Reported sigmas are statistical only** and ignore batch-to-batch correlation of the fission source,
  so the true uncertainty is somewhat larger.
- **The core_xy plot is aliased.** 800 pixels over 160 cm is 0.2 cm per pixel, coarser than the pin
  features, so individual pins and guide tubes do not resolve.
