#!/bin/bash
shutdown -h +240
apt-get update -qq && apt-get install -y -qq mdadm python3-venv > /dev/null
mdadm --create /dev/md0 --level=0 --force --run --raid-devices=$(ls /dev/disk/by-id/google-local-nvme-ssd-* | wc -l) /dev/disk/by-id/google-local-nvme-ssd-*
mkfs.ext4 -q -F /dev/md0 && mkdir -p /raw && mount /dev/md0 /raw
D=/dev/disk/by-id/google-morphot-data; blkid $D || mkfs.ext4 -q $D        # this script runs at every boot: never format a disk that holds files
mkdir -p /data && mount $D /data
chmod 777 /raw /data
python3 -m venv /opt/v && /opt/v/bin/pip -q install "huggingface_hub[hf_xet]" polars openslide-python openslide-bin pillow scipy numpy
touch /data/READY; chmod 666 /data/READY
