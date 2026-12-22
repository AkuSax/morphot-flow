#!/bin/bash
set -e
sudo mkfs.ext4 -q -F /dev/disk/by-id/google-local-nvme-ssd-0 && sudo mkdir -p /ssd && sudo mount /dev/disk/by-id/google-local-nvme-ssd-0 /ssd && sudo chmod 777 /ssd
nohup setsid bash /tmp/pull.sh $1 > /ssd/pull.log 2>&1 < /dev/null &
mkdir -p /ssd/hf && cd /ssd && curl -s http://$1:8000/hf.tar | tar x
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader; nproc; df -h /ssd | tail -1; ls /models
