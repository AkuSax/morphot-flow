set -eu
B=gs://agrosbio-morphot-data/experiments/density_decomp/v2_fixed
gcloud --project=agrosbio storage cp $B/code/{decomp,vm_eval,vm_build}.py .
python -u vm_eval.py
gzip -kf halves.json
gcloud --project=agrosbio storage cp halves.json.gz "$B/halves.json.gz"
