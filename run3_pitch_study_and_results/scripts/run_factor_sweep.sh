#!/bin/zsh
# Six-factor formula vs pitch at E* = 13.0 wt%, rods out, cold and hot.
cd "${0:A:h}/.."   # outputs land in run3_pitch_study_and_results/
for p in 1.00 1.05 1.10 1.15 1.20 1.26 1.35 1.45 1.55 1.65 1.80 1.95 2.10 2.30; do
  for s in CZP HFP; do
    d=pitch_factors/p${p}_${s}_ACO
    [[ -f $d/keff.json ]] && continue
    ../run_case.sh $d --state $s --rods ACO --enr 13.0 --pitch $p --no-plot --factors || exit 1
  done
done
