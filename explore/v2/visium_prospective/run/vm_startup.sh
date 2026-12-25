#!/bin/bash
# morphot-p2run-gpu: P2 prospective run. Resumable: finished sections are read back from the bucket.
shutdown -h +300
mkfs.ext4 -q -F /dev/disk/by-id/google-local-nvme-ssd-0; mkdir -p /ssd; mount /dev/disk/by-id/google-local-nvme-ssd-0 /ssd; chmod 777 /ssd
exec > /ssd/startup.log 2>&1
set -x
B=gs://agrosbio-morphot-data; R=$B/experiments/visium_prospective/run; S=$B/staging
mkdir -p /ssd/{repo,raw/zen,work,logs,molf_ckpt,stardist/2D_versatile_he}
gcloud storage cp $R/code.tar /ssd/code.tar && tar -xf /ssd/code.tar -C /ssd/repo
(while true; do sleep 60; cp /ssd/startup.log /ssd/logs/startup.log; gcloud storage cp -q /ssd/logs/*.log $R/logs/ ; done) > /dev/null 2>&1 &
pip uninstall -y torchaudio > /dev/null 2>&1
pip install -q "timm==1.0.32" "numpy==2.2.6" "scikit-learn==1.7.2" "joblib==1.6.0" "huggingface_hub[hf_xet]" scipy pyyaml ruamel.yaml torchdiffeq flow_matching einops h5py tifffile imagecodecs opencv-python-headless pandas pyarrow pillow
python3 -c "import numpy,sklearn,joblib,torch,timm;print('VERSIONS',numpy.__version__,sklearn.__version__,joblib.__version__,torch.__version__,timm.__version__)"
rm -rf /ssd/sd; pip install -q virtualenv && python3 -m virtualenv -q /ssd/sd && /ssd/sd/bin/pip install -q "tensorflow-cpu==2.17.1" "stardist==0.9.1" "csbdeep==0.8.1" "numpy<2" scipy "setuptools<70"
/ssd/sd/bin/pip freeze | grep -iE "tensorflow|stardist|csbdeep|numpy"
(gcloud storage cp $B/morphot_data_snap/hf.tar /ssd/hf.tar && tar -xf /ssd/hf.tar -C /ssd && rm /ssd/hf.tar) &
git clone -q https://github.com/susuhu/MoLF.git /ssd/MoLF; git -C /ssd/MoLF checkout -q a59ed24c67f91d7dd1ac912b634f18a6152f2167; git -C /ssd/MoLF rev-parse HEAD
python3 - <<'P'
from huggingface_hub import hf_hub_download as d
for s in "01":
    for f in (f"ckpt/latent_flow/latent_flow_split_{s}.pt", f"ckpt/latent_vae/latent_vae_split_{s}.pth"):
        d("HuSusu/MoLF", filename=f, local_dir="/ssd/molf_ckpt")
P
gcloud storage cp $B/experiments/visium_prospective/pre_freeze/hest_gates/python_2D_versatile_he.zip /ssd/stardist/
python3 -m zipfile -e /ssd/stardist/python_2D_versatile_he.zip /ssd/stardist/2D_versatile_he/
gcloud storage cp $S/visium_ffpe_lung_gse273378/geo/GSE273378_RAW.tar /ssd/raw/lung.tar &
gcloud storage cp "$S/visium_ffpe_lung_gse273378/zenodo_21842070/*.tif" /ssd/raw/zen/ &
gcloud storage cp $S/visium_hd_breast_prostate_gse359140/geo/GSE359140_RAW.tar /ssd/raw/brca.tar &
gcloud storage cp $S/visium_hd_liver_zenodo24721402/zenodo_24721402/VisiumHD.zip /ssd/raw/liver.zip &
wait %2 %3 %4 %5 %6
chmod -R 777 /ssd
cd /ssd/repo/morphot_flow/explore/v2/visium_prospective/run
python3 verify_vm.py || { echo VERIFY_FAILED; touch /ssd/VERIFY_FAILED; exit 1; }
chmod -R 777 /ssd
bash vm_pipeline.sh
