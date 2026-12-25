#!/bin/bash
# Refit from archived data only. Never overwrite the original results.
set -euo pipefail
cd /ssd/code
export MOLF_GENES=/ssd/code/genes.yaml
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
bash ridge.sh
bash eval.sh
