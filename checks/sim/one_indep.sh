#!/bin/bash
# one independent replicate: D n theta burn seed
D=$1; n=$2; th=$3; burn=$4; seed=$5
line=$(./ergm_sim -n $n -lam 1 -theta $th -m te -dcap $D -stopE 1e9 -burn $burn -sweeps 1 -every 1 -seed $seed | grep '^s ' | tail -1)
echo "D$D n$n th$th seed$seed $line" >> runs_indep/out_D${D}_n${n}_th${th}.txt
