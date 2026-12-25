#!/bin/bash
# Ephemeral Spot A100 VM startup for Stream 2A: 389 clean non-demo HEST-1k Visium cache + offline model cache.
shutdown -h +300
mkfs.ext4 -q -F /dev/disk/by-id/google-local-nvme-ssd-0
mkdir -p /ssd
mount /dev/disk/by-id/google-local-nvme-ssd-0 /ssd
chmod 777 /ssd
exec > /ssd/startup.log 2>&1
set -ux

B=gs://agrosbio-morphot-data
mkdir -p /ssd/{code,hest,model_cache,out,hf}

gcloud storage cp "$B/experiments/hest_cache/code/*" /ssd/code/

pip uninstall -y torchaudio > /dev/null 2>&1 || true
pip install -q -U timm transformers "huggingface_hub[hf_xet]" scipy pyyaml h5py anndata pandas opencv-python-headless

(gcloud storage cp "$B/morphot_data_snap/hf.tar" /ssd/hf.tar && tar -xf /ssd/hf.tar -C /ssd && rm -f /ssd/hf.tar) &
wait

chmod -R 777 /ssd
touch /ssd/READY
