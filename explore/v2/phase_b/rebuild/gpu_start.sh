#!/bin/bash
# morphot-b GPU machine: mounts the data machine (metadata "src") and works through its queue. Lost machines cost one job each.
shutdown -h +${PB_MINUTES:-360}
exec > /var/log/morphot-b.log 2>&1
set -x
export HOME=/root
SRC=$(curl -s -H Metadata-Flavor:Google http://metadata.google.internal/computeMetadata/v1/instance/attributes/src)
mountpoint -q /ssd || { mkfs.ext4 -q -F /dev/disk/by-id/google-local-nvme-ssd-0; mkdir -p /ssd; mount /dev/disk/by-id/google-local-nvme-ssd-0 /ssd; }
chmod 777 /ssd
export DEBIAN_FRONTEND=noninteractive
apt-get update -qq; apt-get install -y -qq nfs-common > /dev/null
mkdir -p /data; until mountpoint -q /data; do mount -t nfs -o rw,hard,noatime $SRC:/data /data || sleep 10; done
mkdir -p /ssd/hf /ssd/code && tar xf /data/hf.tar -C /ssd
cp -r /data/code/. /ssd/code/
# logs survive a deleted machine
mkdir -p /data/work/log/gpu
( while true; do cp /var/log/morphot-b.log /data/work/log/gpu/$(hostname).boot.log; for f in /ssd/*.log; do [ -f $f ] && cp $f /data/work/log/gpu/$(hostname).$(basename $f); done; sleep 30; done ) &
LOGS=$!
pip uninstall -y torchaudio > /dev/null 2>&1
(python3 -m pip install -q -U timm transformers openslide-python openslide-bin scipy > /ssd/pip.log 2>&1 && touch /ssd/TORCH_OK) &
T=$!
# StarDist runs on TensorFlow, in its own environment
(export HOME=/root; curl -LsSf https://astral.sh/uv/install.sh | env UV_INSTALL_DIR=/opt/uv sh && /opt/uv/uv venv -p 3.11 /ssd/sd \
 && /opt/uv/uv pip install -p /ssd/sd/bin/python "numpy<2" "setuptools<80" "tensorflow[and-cuda]==2.15.1" "stardist==0.9.1" csbdeep openslide-python openslide-bin pillow scipy && touch /ssd/SD_OK) > /ssd/uv.log 2>&1 &
S=$!
wait $T $S
bash /data/code/rebuild/gpu_run.sh
# the machine stops itself once STOP is in the queue; its timer covers everything else
while [ ! -f /data/q/STOP ]; do sleep 60; done
sleep 120; shutdown -h now
