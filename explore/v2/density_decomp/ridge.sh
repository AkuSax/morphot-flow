set -eu
B=gs://agrosbio-morphot-data/experiments/density_decomp/v2_fixed
gcloud --project=agrosbio storage cp $B/code/{decomp,vm_ridge,vm_eval,vm_build,verify_inputs}.py .
gcloud --project=agrosbio storage cp "$B/halves.json.gz" reference.json.gz
python verify_inputs.py
python -u vm_ridge.py
echo RIDGE_DONE
