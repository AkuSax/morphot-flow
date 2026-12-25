#!/bin/bash
# download the per-section outputs of every finished section
cd "$(dirname "$0")"
R=gs://agrosbio-morphot-data/experiments/visium_prospective/run
for sid in $(gcloud storage ls $R/done/ 2>/dev/null | tr -d '\r' | sed 's#.*/##; s/\.json$//'); do
  [ -f sections/$sid/trust.npz ] && continue
  mkdir -p sections/$sid
  gcloud storage cp -q $R/sections/$sid/score.json $R/sections/$sid/genes.npz $R/sections/$sid/trust.npz sections/$sid/ 2>/dev/null
done
ls sections | wc -l; du -sh sections
