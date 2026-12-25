#!/bin/bash
# morphot-stpath-gpu: On-demand A100-40GB for Phase 2 Stream 2B (STPath + 4-Encoder Audit).
# Failsafe: auto-shutdown after 240 min if not deleted earlier.
shutdown -h +240
if [ -e /dev/disk/by-id/google-local-nvme-ssd-0 ]; then
  mkfs.ext4 -q -F /dev/disk/by-id/google-local-nvme-ssd-0
  mkdir -p /ssd
  mount /dev/disk/by-id/google-local-nvme-ssd-0 /ssd
else
  mkdir -p /ssd
fi
chmod 777 /ssd
exec > /ssd/startup.log 2>&1
set -x

B=gs://agrosbio-morphot-data
OUT_GCS=$B/experiments/stpath_multibackbone
mkdir -p /ssd/{code,model_cache,p1_cache,p1_raw/new/img,p1_raw/src,p1_stored,p2_cache/sections,p2_raw/zen,p2_raw/tmp,work/p1,work/p2,logs}

# Periodic log upload
(while true; do
  sleep 45
  cp /ssd/startup.log /ssd/logs/startup.log 2>/dev/null || true
  gcloud storage cp -q /ssd/logs/*.log $OUT_GCS/logs/ 2>/dev/null || true
done) > /dev/null 2>&1 &

# Install dependencies (system packages first, then pip)
apt-get update -qq && apt-get install -y -qq aria2 > /dev/null 2>&1 || true
pip uninstall -y torchaudio > /dev/null 2>&1 || true
pip install -q "timm>=1.0.9" "transformers>=4.44" "safetensors" "anndata" "scanpy" \
  "einops" "openslide-python" "openslide-bin" "polars" "opencv-python-headless" \
  "tifffile" "imagecodecs" "h5py" "scipy" "pyyaml" "scikit-learn" "pandas" \
  "pyarrow" "pillow" "pytest" "tqdm"

python3 -c "import torch, timm, transformers, anndata, scanpy, cv2, openslide, polars; print('DEPS_OK', torch.__version__, torch.cuda.is_available(), timm.__version__, transformers.__version__)"

# Clone STPath repo and record exact commit SHA
git clone -q https://github.com/Graph-and-Geometric-Learning/STPath.git /ssd/STPath
git -C /ssd/STPath rev-parse HEAD > /ssd/stpath_commit.txt
cat /ssd/stpath_commit.txt

# 1. Pull offline model cache (100% from GCS, zero HF token needed)
(gcloud storage cp -q $B/model_cache/phase2_models.tar /ssd/phase2_models.tar \
  && gcloud storage cp -q $B/model_cache/manifest.json /ssd/model_cache_manifest.json \
  && tar -xf /ssd/phase2_models.tar -C /ssd \
  && rm -f /ssd/phase2_models.tar \
  && ls -lh /ssd/model_cache /ssd/model_cache/stpath 2>/dev/null || true \
  && touch /ssd/MODELS_READY) &

# 2. Pull cached P1 spots, UNI2-h features, MoLF preds, ridge preds, and stored align/manifest
(gcloud storage cp -q -r $B/b_data/stored/align $B/b_data/stored/a1_manifest.json $B/b_data/stored/manifest.json /ssd/p1_stored/ \
  && gcloud storage cp -q -r $B/experiments/density_decomp/spots /ssd/p1_cache/ \
  && gcloud storage cp -q -r $B/experiments/density_decomp/features /ssd/p1_cache/ \
  && gcloud storage cp -q -r $B/experiments/density_decomp/molf /ssd/p1_cache/ \
  && gcloud storage cp -q -r $B/experiments/density_decomp/ridge /ssd/p1_cache/ \
  && touch /ssd/P1_CACHE_READY) &

# 3. Pull cached P2 section outputs (units.npz, nuclei.npz, molf.npz, features.npy, meta.json, score.json)
(gcloud storage cp -q -r $B/experiments/visium_prospective/run/sections /ssd/p2_cache/ \
  && touch /ssd/P2_CACHE_READY) &

# 4. Pull P2 raw archives for native 112 um patch recropping
(gcloud storage cp -q $B/staging/visium_ffpe_lung_gse273378/geo/GSE273378_RAW.tar /ssd/p2_raw/lung.tar \
  && touch /ssd/P2_LUNG_RAW_READY) &
(gcloud storage cp -q "$B/staging/visium_ffpe_lung_gse273378/zenodo_21842070/*.tif" /ssd/p2_raw/zen/ \
  && touch /ssd/P2_ZEN_RAW_READY) &
(gcloud storage cp -q $B/staging/visium_hd_breast_prostate_gse359140/geo/GSE359140_RAW.tar /ssd/p2_raw/brca.tar \
  && touch /ssd/P2_BRCA_RAW_READY) &
(gcloud storage cp -q $B/staging/visium_hd_liver_zenodo24721402/zenodo_24721402/VisiumHD.zip /ssd/p2_raw/liver.zip \
  && touch /ssd/P2_LIVER_RAW_READY) &

# 5. Start kidney H&E download (matches density_decomp/vm_kidney.sh)
(mkdir -p /ssd/kid && cd /ssd/kid \
  && aria2c -q -c -x 8 -s 8 -k 4M --file-allocation=none --max-tries=20 --retry-wait=5 -o he.zip https://zenodo.org/api/records/15789780/files/Xenium_HE.staining.zip/content \
  && python3 -c "
import zipfile, shutil, tifffile, numpy as np
z = zipfile.ZipFile('/ssd/kid/he.zip')
n = [a for a in z.namelist() if a.endswith('0060390.tiff') and '__MACOSX' not in a]
assert len(n) == 1, n
with z.open(n[0]) as a, open('/ssd/kid/he.tiff', 'wb') as b:
    shutil.copyfileobj(a, b, 16 << 20)
a = tifffile.imread('/ssd/kid/he.tiff', series=0, level=0)
a = np.moveaxis(a, 0, -1) if a.shape[0] in (3, 4) else a
tifffile.imwrite('/ssd/p1_raw/new/img/6711ae4f8e_0060390.tif', a[..., :3], tile=(512, 512), photometric='rgb', compression='deflate', bigtiff=True, maxworkers=6)
print('KIDNEY_TIF_SHAPE', a.shape)
" \
  && rm -f /ssd/kid/he.tiff /ssd/kid/he.zip \
  && touch /ssd/KIDNEY_READY) &

wait
chmod -R 777 /ssd
ls -la /ssd/*_READY /ssd/stpath_commit.txt
nvidia-smi
touch /ssd/READY
echo "STARTUP_COMPLETE"
