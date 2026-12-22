#!/bin/bash
# Largest samples first, 10 at a time. A failed sample is listed, never skipped silently.
export HF_TOKEN_FILE=/raw/.t HF_HUB_DISABLE_PROGRESS_BARS=1 HF_XET_HIGH_PERFORMANCE=1 POLARS_MAX_THREADS=8 HF_HOME=/raw/hf
mkdir -p /data/x /data/log
xargs -a /tmp/ids.txt -P 10 -I{} sh -c '/opt/v/bin/python /tmp/prep.py {} /data/x /raw > /data/log/{}.log 2>&1 || echo {} >> /data/log/FAILED'
touch /data/PREP_FINISHED
