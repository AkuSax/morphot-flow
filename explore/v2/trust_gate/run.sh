#!/bin/bash
# Whole pipeline from this folder (Git Bash). Caches about 0.5 GB in cache/.
set -e
cd "$(dirname "$0")"
export PATH="$HOME/anaconda3/envs/cpgpt:$HOME/anaconda3/envs/cpgpt/Library/bin:$PATH" OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 PYTHONDONTWRITEBYTECODE=1
three() { for p in 0 1 2; do python build.py "$1" $p 3 & done; for j in $(jobs -p); do wait "$j"; done; }
python build.py hest
three nested
python build.py merge
three features
three outcomes
python evaluate.py
python report.py
python -m unittest -v test_trust_gate
