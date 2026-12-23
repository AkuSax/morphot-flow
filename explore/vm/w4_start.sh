#!/bin/bash
# GPU machine for H24. Metadata: src = internal address of the data machine, which serves /data on port 8000.
shutdown -h +330
SRC=$(curl -s -H Metadata-Flavor:Google http://metadata.google.internal/computeMetadata/v1/instance/attributes/src)
blkid /dev/disk/by-id/google-local-nvme-ssd-0 || mkfs.ext4 -q /dev/disk/by-id/google-local-nvme-ssd-0
mkdir -p /ssd && mount /dev/disk/by-id/google-local-nvme-ssd-0 /ssd
pip uninstall -y torchaudio > /dev/null 2>&1
pip install -q -U timm transformers accelerate "huggingface_hub[hf_xet]" scipy > /tmp/pip.log 2>&1 &
mkdir -p /ssd/x /ssd/xn /ssd/out && chmod -R 777 /ssd
(cd /ssd/out && nohup python3 -m http.server 8000 > /dev/null 2>&1 &)
curl -s http://$SRC:8000/hf.tar | tar x -C /ssd &
curl -s http://$SRC:8000/code.tar | tar x -C /ssd &
get() { for u in "$@"; do until curl -sf --retry 5 -o "/ssd/$u.part" "http://$SRC:8000/$u"; do sleep 20; done; mv "/ssd/$u.part" "/ssd/$u"; done; }
export -f get; export SRC
curl -s http://$SRC:8000/x/ | grep -o '>[A-Z0-9]*\.json<' | tr -d '><' | sed 's/.json//' | sort > /ssd/hest.txt
curl -s http://$SRC:8000/xn/ | grep -o '>[A-Z0-9]*\.56\.npy<' | tr -d '><' | sed 's/.56.npy//' | sort > /ssd/new.txt
xargs -a /ssd/hest.txt -P 8 -I{} bash -c 'get x/{}.json x/{}.cells.npz x/{}.counts.npz x/{}.56.npy; touch /ssd/x/{}.done'
wait $(jobs -p | tail -3)
(xargs -a /ssd/new.txt -P 4 -I{} bash -c 'get xn/{}.56.npy'; touch /ssd/NEW) &
chmod -R 777 /ssd; echo "$(ls /ssd/x/*.done | wc -l) sections" > /ssd/READY
cd /ssd/code/vm && HF_HOME=/ssd/hf HF_HUB_OFFLINE=1 python3 -u deep_all.py /ssd/x /ssd/xn /ssd/code/feats /ssd/code/feats/basis.npz /ssd/out > /ssd/out/log.txt 2>&1
