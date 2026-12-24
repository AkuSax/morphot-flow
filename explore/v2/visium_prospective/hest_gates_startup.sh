#!/bin/bash
# Ephemeral Spot A100 VM startup for Priority 2 pre-freeze §7 HEST trust gates + weight manifest.
shutdown -h +180
mkfs.ext4 -q -F /dev/disk/by-id/google-local-nvme-ssd-0
mkdir -p /ssd
mount /dev/disk/by-id/google-local-nvme-ssd-0 /ssd
chmod 777 /ssd
exec > /ssd/startup.log 2>&1
set -ux

B=gs://agrosbio-morphot-data
mkdir -p /ssd/{code,ref,hest,molf_ckpt,out,stardist_cache}

gcloud storage cp "$B/experiments/visium_prospective/pre_freeze/hest_gates_code/*" /ssd/code/
gcloud storage cp "$B/experiments/visium_prospective/pre_freeze/hest_gates_ref/*" /ssd/ref/

pip uninstall -y torchaudio > /dev/null 2>&1 || true
pip install -q -U timm "huggingface_hub[hf_xet]" scipy pyyaml ruamel.yaml torchdiffeq flow_matching einops h5py anndata scikit-learn joblib pandas

git clone -q https://github.com/susuhu/MoLF.git /ssd/MoLF
git -C /ssd/MoLF checkout -q a59ed24c67f91d7dd1ac912b634f18a6152f2167
git -C /ssd/MoLF rev-parse HEAD

(gcloud storage cp "$B/morphot_data_snap/hf.tar" /ssd/hf.tar && tar -xf /ssd/hf.tar -C /ssd && rm -f /ssd/hf.tar) &

python3 - <<'PY'
from huggingface_hub import hf_hub_download as d
import hashlib
for s in "01":
    for f in (f"ckpt/latent_flow/latent_flow_split_{s}.pt", f"ckpt/latent_vae/latent_vae_split_{s}.pth"):
        p = d("HuSusu/MoLF", filename=f, local_dir="/ssd/molf_ckpt")
        print("SHA256", f, hashlib.sha256(open(p, "rb").read()).hexdigest())
PY

wait
chmod -R 777 /ssd
touch /ssd/READY