#!/bin/zsh
cd /Users/jeevanvenkatesan/nuce403_project
for e in 8 10 12 14 16 19.75; do for r in ACI ACO; do
  ./run_case.sh sweep/enr${e}_${r} --state CZP --rods $r --enr $e --no-plot || exit 1
done; done
