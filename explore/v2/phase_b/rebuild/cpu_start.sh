#!/bin/bash
# morphot-b data machine. Runs at every boot: never format a disk that holds files.
shutdown -h +1440
export DEBIAN_FRONTEND=noninteractive
D=/dev/disk/by-id/google-morphot-b-data; blkid $D || mkfs.ext4 -q -E lazy_itable_init=0,lazy_journal_init=0 $D
mkdir -p /data && mountpoint -q /data || mount -o discard,noatime $D /data
ls /dev/disk/by-id/google-local-nvme-ssd-* >/dev/null 2>&1 && ! mountpoint -q /ssd && {
  apt-get update -qq; apt-get install -y -qq mdadm > /dev/null
  mdadm --create /dev/md0 --level=0 --force --run --raid-devices=$(ls /dev/disk/by-id/google-local-nvme-ssd-* | wc -l) /dev/disk/by-id/google-local-nvme-ssd-*
  mkfs.ext4 -q -F /dev/md0 && mkdir -p /ssd && mount /dev/md0 /ssd; chmod 777 /ssd; }
chmod 777 /data
apt-get update -qq && apt-get install -y -qq python3-venv python3-pip aria2 nfs-kernel-server pigz tmux > /dev/null
[ -x /opt/v/bin/python ] || { python3 -m venv /opt/v && /opt/v/bin/pip -q install -U pip && /opt/v/bin/pip -q install numpy scipy threadpoolctl polars pillow openslide-python openslide-bin opencv-python-headless tifffile imagecodecs "zarr>=2.18"; }
[ -x /opt/sd/bin/python ] || { python3 -m venv /opt/sd && /opt/sd/bin/pip -q install -U pip && /opt/sd/bin/pip -q install "numpy<2" "tensorflow-cpu==2.15.1" "stardist==0.9.1" csbdeep openslide-python openslide-bin pillow scipy; }
mkdir -p /data/b /data/raw/src /data/raw/new && ln -sfn /data/raw /raw
chmod -R a+rwX /data/raw /data/b
echo "/data *(rw,sync,no_root_squash,no_subtree_check)" > /etc/exports.d/b.exports 2>/dev/null || echo "/data *(rw,async,no_root_squash,no_subtree_check)" >> /etc/exports
sed -i 's/(rw,sync,/(rw,async,/' /etc/exports.d/b.exports 2>/dev/null
sed -i 's/^RPCNFSDCOUNT=.*/RPCNFSDCOUNT=64/' /etc/default/nfs-kernel-server
systemctl restart nfs-kernel-server
touch /data/READY
