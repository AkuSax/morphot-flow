#!/bin/bash
set -ux
shutdown -h +180

# Format and mount local NVMe SSD if attached
if [ -e /dev/disk/by-id/google-local-nvme-ssd-0 ]; then
  mkfs.ext4 -q -F /dev/disk/by-id/google-local-nvme-ssd-0
  mkdir -p /ssd
  mount /dev/disk/by-id/google-local-nvme-ssd-0 /ssd
  chmod 777 /ssd
else
  mkdir -p /ssd
  chmod 777 /ssd
fi

exec > /ssd/startup.log 2>&1
echo "=== STARTUP BEGIN $(date -u) ==="

# Detect python/pip
PY=$(which python3)
echo "Python: $PY ($($PY --version))"

# Install required packages for UNI2-h and MoLF
pip uninstall -y torchaudio > /dev/null 2>&1 || true
pip install -q -U timm "huggingface_hub[hf_xet]" scipy pyyaml torchdiffeq flow_matching einops

# Clone susuhu/MoLF
if [ ! -d /ssd/MoLF ]; then
  git clone --depth 1 https://github.com/susuhu/MoLF.git /ssd/MoLF
fi

# Pull cached HF UNI2-h from GCS (zero egress in us-central1)
mkdir -p /ssd/hf /ssd/molf_ckpt /ssd/x56 /ssd/uni2h_1536_ext /ssd/molf_preds /ssd/x_meta
echo "=== Pulling HF UNI2-h cache from GCS ==="
gcloud storage cp gs://agrosbio-morphot-data/morphot_data_snap/hf.tar /ssd/hf.tar
tar -xf /ssd/hf.tar -C /ssd/
rm -f /ssd/hf.tar
ls -la /ssd/hf/hub/

# Download ungated MoLF checkpoints from HuggingFace
echo "=== Downloading HuSusu/MoLF checkpoints ==="
$PY -c "
from huggingface_hub import hf_hub_download
for f in [
    'ckpt/latent_flow/latent_flow_split_0.pt',
    'ckpt/latent_flow/latent_flow_split_1.pt',
    'ckpt/latent_vae/latent_vae_split_0.pth',
    'ckpt/latent_vae/latent_vae_split_1.pth',
]:
    p = hf_hub_download('HuSusu/MoLF', filename=f, local_dir='/ssd/molf_ckpt')
    print('Downloaded:', p)
"

echo "=== STARTUP READY $(date -u) ==="
touch /ssd/READY
