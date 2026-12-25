#!/bin/bash
# runs the four stages concurrently; safe to run again (finished sections are skipped)
cd /ssd/repo/morphot_flow/explore/v2/visium_prospective/run
R=gs://agrosbio-morphot-data/experiments/visium_prospective/run
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 HF_HOME=/ssd/hf HF_HUB_OFFLINE=1
python3 resume.py
# upload every stage's intermediates as soon as they exist, so a preemption never loses them
(while true; do for d in /ssd/work/*/; do s=$(basename $d)
  for stage in PREP:"units.npz meta.json" NUC:nuclei.npz GPU:"molf.npz features.npy"; do k=${stage%%:*}
    [ -f $d/${k}_DONE ] && [ ! -f $d/${k}_UP ] && (cd $d && gcloud storage cp -q ${stage#*:} $R/stage/$s/) && touch $d/${k}_UP
  done; done; sleep 30; done) > /ssd/logs/stage_upload.log 2>&1 &
OMP_NUM_THREADS=3 python3 prep.py > /ssd/logs/prep.log 2>&1 &
for i in 0 1 2; do TF_NUM_INTRAOP_THREADS=3 OMP_NUM_THREADS=3 /ssd/sd/bin/python nuclei.py $i 3 > /ssd/logs/nuclei$i.log 2>&1 & P[$i]=$!; done
OMP_NUM_THREADS=3 python3 gpu.py > /ssd/logs/gpu.log 2>&1 &
for i in 0 1 2 3 4 5; do OMP_NUM_THREADS=3 MKL_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 python3 score.py $i 6 > /ssd/logs/score$i.log 2>&1 & S[$i]=$!; done
wait ${S[@]}
for f in /ssd/work/*/FAILED; do [ -f "$f" ] && echo "$f: $(cat $f)"; done > /ssd/logs/failed.log
cp /ssd/startup.log /ssd/logs/startup.log
gcloud storage cp -q /ssd/logs/*.log /ssd/work/weights_verified.json /ssd/work/verify_vm.json $R/logs/
date -u +%FT%TZ > /ssd/PIPELINE_DONE
gcloud storage cp -q /ssd/PIPELINE_DONE $R/PIPELINE_DONE
