#!/bin/bash
# Independent-replicate runs for Table 1 of the AoS draft (one chain per replicate from ER, last sweep only).
# Burn-in 40 sweeps (150 for D=20, theta=0.5): TE reaches stationarity within ~10 (~80) sweeps in runs_clt trajectories.
cd "$(dirname "$0")"
mkdir -p runs_indep
rm -f runs_indep/out_*.txt
date > runs_indep/_start.txt
{ time xargs -P 10 -n 5 ./one_indep.sh < jobs_indep.txt ; } 2> runs_indep/_timing.txt
date >> runs_indep/_start.txt
wc -l runs_indep/out_*.txt
