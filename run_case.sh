#!/bin/zsh
# usage: run_case.sh <dir> <args to openmc_microPWR.py...>   (runs one case in its own folder, logs wall time)
export OPENMC_CROSS_SECTIONS=/Users/jeevanvenkatesan/nuclear_data/endfb-viii.0-hdf5/cross_sections.xml
export PATH=/opt/homebrew/Caskroom/miniforge/base/envs/openmc/bin:$PATH MPLBACKEND=Agg
ROOT=/Users/jeevanvenkatesan/nuce403_project
d=$1; shift
mkdir -p $d && cd $d || exit 1
s=$(date +%s)
python $ROOT/openmc_microPWR.py "$@" > run.log 2>&1; rc=$?
echo $(( $(date +%s) - s )) > wall_seconds.txt
echo "$d rc=$rc wall=$(cat wall_seconds.txt)s $(tail -1 run.log)"
exit $rc
