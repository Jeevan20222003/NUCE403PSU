# NUCE 403 micro-PWR, iteration 2 results

OpenMC 0.15.3, ENDF/B-VIII.0 HDF5 library, depletion chain `chain_endfb80_pwr.xml` (thermal spectrum).
All uncertainties are 1 sigma, statistical only. Reactivity differences are 1/k_a - 1/k_b in pcm.

**Selected enrichment: E\* = 13.00 wt% U-235.**

## 1. Design summary

| Item | Value |
|---|---|
| Fuel | UO2, 10.4 g/cm3, 13.00 wt% U-235, U-234 set explicitly (0.0089 x U-235 wt%) |
| Clad | Zircaloy-4, 6.56 g/cm3 |
| Coolant / moderator | Light water: 0.998 g/cm3 at 293.6 K (CZP), 0.72 g/cm3 at 565 K (HFP) |
| Reflector | Water, radial (out to 80 cm radius) and axial (20 cm top and bottom) |
| Controls | B4C rods, 90 at% B-10, in the 25 guide tubes of every assembly |
| Lattice | 17 x 17, pitch 1.26 cm, 264 fuel pins per assembly |
| Core | 21 assemblies (5 x 5 minus corners), assembly pitch 21.42 cm, 5544 fuel pins |
| Active core size | 107.1 cm across flats, 124.9 cm across the widest diagonal, 120 cm high |
| Size including water reflector | 160 cm diameter, 160 cm high |
| Heavy metal | 3.214 tHM (3647 kg UO2) |
| Power | 20 MWth: 6.22 MW/tHM, 17.3 kW/L of core, 30.1 W/cm average linear heat rate |

Constraints: enrichment (13.00 < 19.75 wt%), lifetime, negative alpha_total and cold shutdown are met
(section 7). **I could not confirm the size and power constraints**: the numerical limits for power,
diameter and height are not in the scripts or the prompts, so the values above are reported without a
pass/fail.

How E\* was chosen (Phase A):

- Linear interpolation of the CZP ACI sweep between 12 and 14 wt% gives k = 0.98 at 13.40 wt%, which
  rounds down to 13.25 wt%.
- Verification at 13.25 wt%: k = 0.97962 ± 0.00045, so k + 2 sigma = 0.98053 > 0.98. Fail.
- Verification at 13.00 wt%: k = 0.97629 ± 0.00051, so k + 2 sigma = 0.97732 < 0.98. Pass.

| Enrichment (wt%) | CZP ACI | CZP ACO |
|---|---|---|
| 8 | 0.90233 ± 0.00050 | 1.45745 ± 0.00046 |
| 10 | 0.93626 ± 0.00048 | 1.47810 ± 0.00047 |
| 12 | 0.96403 ± 0.00050 | 1.49448 ± 0.00041 |
| 14 | 0.98688 ± 0.00048 | 1.50559 ± 0.00042 |
| 16 | 1.00769 ± 0.00046 | 1.51567 ± 0.00042 |
| 19.75 | 1.03977 ± 0.00049 | 1.52927 ± 0.00043 |

![Enrichment sweep](sweep.png)

## 2. Methodology

**Static cases** (sweep, verification, BOL): 20000 particles per batch, 250 batches, 50 inactive
(200 active), about 60 to 85 s each. Temperatures use interpolation between library temperatures.
The initial source is uniform over the fissionable part of the core box.

Why 50 inactive batches is enough: Shannon entropy on a 10 x 10 x 10 mesh, read from each BOL
statepoint, settles well before batch 51.

| Case | H, batch 1 | H, mean of batches 41-50 | H, active mean ± batch std | Within 3 std of active mean from batch | Drift over 200 active batches |
|---|---|---|---|---|---|
| CZP ACO | 9.658 | 9.4400 | 9.4519 ± 0.0100 | 15 | -0.0004 |
| CZP ACI | 9.645 | 9.4761 | 9.4774 ± 0.0108 | 11 | +0.0025 |
| HFP ACO | 9.665 | 9.5314 | 9.5362 ± 0.0075 | 12 | +0.0002 |
| HFP ACI | 9.645 | 9.5922 | 9.5878 ± 0.0064 | 7 | -0.0056 |
| FUEL ACO | 9.662 | 9.4566 | 9.4517 ± 0.0099 | 19 | -0.0049 |
| MOD ACO | 9.662 | 9.5390 | 9.5371 ± 0.0082 | 30 | -0.0089 |

The slowest case (MOD ACO) settles by batch 30, leaving 20 batches of margin, and no case drifts across
the active batches by more than its batch-to-batch scatter. 200 active batches of 20000 gives sigma(k)
of about 45 to 50 pcm, small against every reactivity difference reported here.

**Depletion** (`deplete_microPWR.py`): HFP, all rods out, constant 20 MWth, CECM predictor-corrector,
energy-deposition normalisation, 10000 particles x 150 batches (50 inactive) per transport solve, whole
core as one depletable fuel material (no spatial burnup). Time steps: 0.5, 1.5, 3, 5, 10, 10, 30, 30 days,
then 182.6-day steps to 10.25 years (28 steps, 6.8 hours of run time). The short early steps resolve the
Xe-135 build-up (equilibrium within a few days) and Sm-149 (tens of days), where k changes quickly; after
that k falls slowly and almost linearly, so half-year steps are adequate.

**Changes made to the scripts**: none to `openmc_microPWR.py`. One line added to `deplete_microPWR.py`
(`openmc.deplete.pool.USE_MULTIPROCESSING = False`), because on macOS the depletion worker processes
re-imported the script and relaunched the whole run. It does not affect the physics; the original is
saved as `deplete_microPWR.py.orig`.

## 3. Table 1: k_eff at BOL, E\* = 13.00 wt%

| State | ACO (rods out) | ACI (rods in) |
|---|---|---|
| CZP | 1.50016 ± 0.00045 | 0.97629 ± 0.00051 |
| HFP | 1.39218 ± 0.00046 | 0.85035 ± 0.00047 |

Decomposition cases (ACO): FUEL (fuel 900 K, cold water) 1.47953 ± 0.00047; MOD (cold fuel, water 565 K
at 0.72 g/cm3) 1.41389 ± 0.00047.

## 4. Table 2: coefficients, rod worth, shutdown margin

| Quantity | Value | Definition |
|---|---|---|
| alpha_total | -19.01 ± 0.11 pcm/K | (1/k_CZP - 1/k_HFP) / 272 |
| alpha_Doppler | -1.53 ± 0.05 pcm/K | (1/k_CZP - 1/k_FUEL) / 606.4 |
| alpha_mod | -14.99 ± 0.11 pcm/K | (1/k_CZP - 1/k_MOD) / 271.4 |
| Residual | -174 ± 44 pcm | total - (fuel + moderator) |
| Rod worth, CZP | 35769 ± 57 pcm | 1/k_ACI - 1/k_ACO |
| Rod worth, HFP | 45769 ± 69 pcm | 1/k_ACI - 1/k_ACO |
| Shutdown margin, CZP | +2429 ± 54 pcm as defined | 1/k_ACI - 1 |

- Reactivity changes behind the coefficients: total -5170 ± 31 pcm, fuel -930 ± 29 pcm,
  moderator -4067 ± 31 pcm.
- The residual is about 3.9 sigma from zero: the fuel and moderator effects are not exactly additive
  (the two together fall 174 pcm short of the combined change). Its sigma is propagated from the four
  k values directly, since k_CZP cancels to a single term.
- **Sign of the shutdown margin.** The formula given, 1/k_ACI - 1, is positive when the core is
  subcritical, the opposite of the stated "negative = subcritical". The core is subcritical:
  k_ACI = 0.97629, i.e. reactivity rho = 1 - 1/k = -2429 ± 54 pcm.
- The moderator coefficient dominates and all three coefficients are negative.

## 5. Lifetime

**Lifetime is greater than 10.25 EFPY.** HFP ACO k never crosses 1.0 in the 10-year run, so there is no
crossing to interpolate: k is 1.39226 ± 0.00094 at BOL and still 1.25906 ± 0.00088 at 10.25 EFPY
(23.3 GWd/tHM). The 4 EFPY requirement is met with a large margin.

| EFPY | k | EFPY | k |
|---|---|---|---|
| 0.000 | 1.39226 | 4.246 | 1.32456 |
| 0.014 (5 d) | 1.38740 | 5.246 | 1.31366 |
| 0.082 (30 d) | 1.38585 | 6.246 | 1.30409 |
| 0.246 (90 d) | 1.38115 | 7.246 | 1.29120 |
| 1.246 | 1.36244 | 8.246 | 1.27971 |
| 2.246 | 1.35011 | 9.246 | 1.26969 |
| 3.246 | 1.33862 | 10.246 | 1.25906 |

Each point is ± 0.0009. Full curve in `deplete_E13.0/letdown.csv`.

![Letdown](deplete_E13.0/letdown.png)

## 6. Figures

### Fuel flux spectrum (HFP, BOL)

Flux per unit lethargy = tally flux / ln(E_hi/E_lo), 300 log-spaced bins, each curve normalised to unit
total fuel flux. Flux below 0.625 eV is 4.8 % of the fuel flux with rods out and 2.9 % with rods in:
the B4C removes thermal neutrons and hardens the spectrum.

![Spectrum](bol_E13.0/spectrum.png)

### Assembly power (HFP, BOL)

Normalised to an average of 1.0 over the 21 fuelled assemblies.

| Case | Peak / average | Location | Relative error of peak |
|---|---|---|---|
| HFP ACO | 1.617 | centre assembly | 0.32 % |
| HFP ACI | 1.323 | centre assembly | 0.37 % |

![Assembly power](bol_E13.0/assembly_power.png)

The core is symmetric, but symmetric assemblies differ by up to about 3 % (ACO) and 4.5 % (ACI), several
times the tallied relative error. The tallied errors ignore batch-to-batch correlation of the fission
source, so the true uncertainty on assembly powers is larger than the 0.3 to 0.4 % quoted.

### Geometry (CZP ACO at E\*)

![Core XY](bol_E13.0/CZP_ACO/core_xy.png)

![Assembly XY](bol_E13.0/CZP_ACO/assembly_xy.png)

![Core XZ](bol_E13.0/CZP_ACO/core_xz.png)

## 7. Constraints checklist

| Constraint | Result | Status |
|---|---|---|
| Enrichment below 19.75 wt% | 13.00 wt% | Pass |
| Lifetime at least 4 EFPY | > 10.25 EFPY (k = 1.259 at end of run) | Pass |
| Negative alpha_total | -19.01 ± 0.11 pcm/K | Pass |
| Cold shutdown, CZP ACI k + 2 sigma <= 0.98 | 0.97629 + 2 x 0.00051 = 0.97732 | Pass |
| Power | 20 MWth | Not checked: limit not provided |
| Diameter | 124.9 cm active core, 160 cm with reflector | Not checked: limit not provided |
| Height | 120 cm active, 160 cm with reflector | Not checked: limit not provided |

## Notes on these results

- **Shutdown, not lifetime, sets the enrichment.** At 13 wt% the core has far more reactivity than the
  4 EFPY target needs, and the rods only just hold it down cold (k = 0.976).
- **Excess reactivity is very large.** k = 1.50 cold and 1.39 hot with rods out, and the model has no
  soluble boron or burnable absorber, so the rods carry all of it.
- **Cold shutdown was checked at BOL only**, with fresh fuel and no xenon, and with every rod inserted
  (no stuck-rod allowance).
- **Depletion is zero-dimensional**: one fuel material for the whole core, rods out for the full 10 years.
