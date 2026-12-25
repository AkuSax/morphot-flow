#!/bin/bash
# Runs both experiments in shards on a 64-core machine, from explore/v2/panel_norm. Resumable: finished sections are skipped.
set -u
mkdir -p cache/logs
run() {  # name shards threads command...
  local name=$1 n=$2 t=$3; shift 3
  for ((k = 0; k < n; k++)); do
    OMP_NUM_THREADS=$t MKL_NUM_THREADS=$t python3 -B "$@" $t $k $n > cache/logs/${name}_$k.log 2>&1 &
  done
}
run exp1 11 2 exp1.py
E1=$(jobs -p)
run cal 14 3 exp2.py calibrate
for p in $(jobs -p); do case " $E1 " in *"$p"*) ;; *) wait $p || echo "calibrate shard failed";; esac; done
echo "calibration finished $(date)"
run new 13 3 exp2.py new
wait
echo "all finished $(date)"
