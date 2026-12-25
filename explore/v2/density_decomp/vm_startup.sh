#!/bin/bash
# morphot-p1 GPU machine. Code and results live in gs://agrosbio-morphot-data/experiments/density_decomp/
shutdown -h +230
mkfs.ext4 -q -F /dev/disk/by-id/google-local-nvme-ssd-0; mkdir -p /ssd; mount /dev/disk/by-id/google-local-nvme-ssd-0 /ssd; chmod 777 /ssd
exec > /ssd/startup.log 2>&1
set -x
B=gs://agrosbio-morphot-data; mkdir -p /ssd/{code,raw/new/img,raw/src,stored,p1,molf_ckpt}
gcloud storage cp "$B/experiments/density_decomp/code/*" /ssd/code/
pip uninstall -y torchaudio > /dev/null 2>&1
pip install -q -U timm "huggingface_hub[hf_xet]" scipy pyyaml torchdiffeq flow_matching einops openslide-python openslide-bin polars opencv-python-headless tifffile imagecodecs ruamel.yaml
git clone -q https://github.com/susuhu/MoLF.git /ssd/MoLF; git -C /ssd/MoLF checkout -q a59ed24c67f91d7dd1ac912b634f18a6152f2167; git -C /ssd/MoLF rev-parse HEAD
(gcloud storage cp $B/morphot_data_snap/hf.tar /ssd/hf.tar && tar -xf /ssd/hf.tar -C /ssd && rm /ssd/hf.tar) &
gcloud storage cp -r $B/b_data/stored/align $B/b_data/stored/a1_manifest.json $B/b_data/stored/manifest.json /ssd/stored/
python3 - <<'P'
from huggingface_hub import hf_hub_download as d
import hashlib
for s in "01":
    for f in (f"ckpt/latent_flow/latent_flow_split_{s}.pt", f"ckpt/latent_vae/latent_vae_split_{s}.pth"):
        p = d("HuSusu/MoLF", filename=f, local_dir="/ssd/molf_ckpt"); print("SHA256", f, hashlib.sha256(open(p, "rb").read()).hexdigest())
P
wait
touch /ssd/READY
