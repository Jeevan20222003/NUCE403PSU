# Run 3 — pitch study and final results write-up

Design point: 13.00 wt% U-235 UO2, 17×17 assemblies, 21 assemblies, 120 cm active height,
water reflector, B4C rods (90% B-10). OpenMC 0.15.3, ENDF/B-VIII.0,
20,000 particles × 250 batches (50 inactive).

## What's in here

| Path | Contents |
|---|---|
| `report/NUCE403_Results_section.docx` | Results section of the group report (BOL, reactivity coefficients, rod worth, shutdown margin, spectrum, power, depletion) |
| `report/NUCE403_Results_Slides.pptx` | Group deck with results slides 4–6 filled |
| `report/build_results.py`, `report/build_slides.py` | Scripts that generated the two files above from the team templates |
| `pitch_sweep/`, `pitch_sweep.csv`, `pitch_sweep.png` | k_eff vs pin pitch (1.00–2.30 cm) for CZP ACO, HFP ACO, CZP ACI, plus infinite pin-cell k_inf |
| `pitch_factors/`, `pitch_factors.log` | Six-factor breakdown (ε, p, f, η, P_FNL, P_TNL) vs pitch, rods out, cold and hot |
| `scripts/` | Sweep drivers and analysis scripts |

The BOL cases (`../bol_E13.0`) and depletion (`../deplete_E13.0`) that the report uses were
committed in run 2; this folder adds the pitch study and the written results.
HDF5 statepoints are not committed (see `.gitignore`).

## Key results (design pitch 1.26 cm)

| Quantity | Value |
|---|---|
| k_eff CZP ACI / ACO | 0.97629 ± 0.00051 / 1.50016 ± 0.00045 |
| k_eff HFP ACI / ACO | 0.85035 ± 0.00047 / 1.39218 ± 0.00046 |
| α_T (total, CZP→HFP, ΔT = 271.4 K) | −19.05 ± 0.11 pcm/K |
| α_Doppler / α_moderator | −1.53 ± 0.05 / −14.99 ± 0.11 pcm/K |
| Integral rod worth ρ_ACI − ρ_ACO (Eq. 6.3) | −35,769 pcm cold, −45,769 pcm hot |
| Cold shutdown, k + 2σ | 0.97732 ≤ 0.98 ✔ |
| Lifetime at 20 MW | > 10.25 EFPY (k = 1.259, 23.3 GWd/tHM) |

Note: `../bol_E13.0/bol_results.json` stores rod worth as the positive magnitude
(1/k_ACI − 1/k_ACO); the report uses the negative sign convention from the course notes.

## Formula check against course notes
- Reactivity coefficients use the exact Δ[(k−1)/k]/ΔT form (Kinetics & Dynamics Eq. 3.1), since k ≠ 1.
- Rod worth follows Eq. 6.3, ρ_int = ρ(inserted) − ρ(withdrawn).
- Known issue: the tallied thermal non-leakage factor P_TNL in `pitch_factors` exceeds 1
  (1.05 CZP, 1.13 HFP at 1.26 cm) because the reflector returns thermal neutrons; it is not
  the ORNL 1/(1+B²L²) definition. The report's six-factor table lists it with that caveat
  (read it as a tally ratio, not a probability).
- Known issue: below 1.204 cm (the guide-tube outer diameter) the guide tubes do not fit in their
  lattice cells, and OpenMC cuts them off at the cell boundary. The 1.00–1.20 cm points in
  `pitch_sweep` are therefore not buildable designs and only show the trend. The pin-cell k_inf
  runs have no guide tubes and are unaffected.

## Reproduce
From this folder:
```
zsh scripts/run_pitch_sweep.sh      # then: python scripts/pitch_analyze.py
zsh scripts/run_factor_sweep.sh     # then: python scripts/factors_analyze.py
python scripts/pincell_kinf.py
```
`../run_case.sh` sets the OpenMC environment; edit its paths for your machine.
