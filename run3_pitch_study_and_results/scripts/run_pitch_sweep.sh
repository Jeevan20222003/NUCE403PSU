#!/bin/zsh
# Pin-pitch sweep at E* = 13.0 wt%: varies the fuel-to-moderator volume ratio.
cd "${0:A:h}/.."   # outputs land in run3_pitch_study_and_results/
for p in 1.00 1.05 1.10 1.15 1.20 1.26 1.35 1.45 1.55 1.65 1.80 1.95 2.10 2.30; do
  for c in "CZP ACO" "HFP ACO" "CZP ACI"; do
    s=${c% *}; r=${c#* }
    d=pitch_sweep/p${p}_${s}_${r}
    [[ -f $d/keff.json ]] && continue
    ../run_case.sh $d --state $s --rods $r --enr 13.0 --pitch $p --no-plot || exit 1
  done
done
