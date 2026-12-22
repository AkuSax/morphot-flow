#!/bin/bash
# GPU machine for W2 and W3. Metadata: src = internal address of the data machine, job = "idle" or "lora FOLD".
shutdown -h +480
M=http://metadata.google.internal/computeMetadata/v1/instance/attributes
SRC=$(curl -s -H Metadata-Flavor:Google $M/src); JOB=$(curl -s -H Metadata-Flavor:Google $M/job)
mkfs.ext4 -q -F /dev/disk/by-id/google-local-nvme-ssd-0; mkdir -p /ssd && mount /dev/disk/by-id/google-local-nvme-ssd-0 /ssd
pip uninstall -y torchaudio > /dev/null 2>&1
pip install -q -U timm transformers accelerate "huggingface_hub[hf_xet]" scipy > /tmp/pip.log 2>&1 &
mkdir -p /ssd/x /ssd/out && chmod 777 /ssd /ssd/x /ssd/out && cd /ssd/x
(cd /ssd/out && nohup python3 -m http.server 8000 > /dev/null 2>&1 &)      # the data machine copies results as they land
curl -s http://$SRC:8000/hf.tar | tar x -C /ssd &
curl -s http://$SRC:8000/code.tar | tar x -C /ssd &
curl -s http://$SRC:8000/x/ | grep -o '>[A-Z0-9]*\.done<' | tr -d '><' | sed 's/.done//' | xargs -P 8 -I{} sh -c "for e in json cells.npz counts.npz 56.npy; do curl -sf --retry 5 -O http://$SRC:8000/x/{}.\$e || exit 1; done; touch {}.done"
wait
chmod -R 777 /ssd; echo "$(ls *.done | wc -l) sections" > /ssd/READY
set -- $JOB
if [ "$1" = lora ]; then
  mkdir -p /ssd/out/lora; cd /ssd/out/lora          # tuning and checkpoints of a machine that vanished
  curl -s http://$SRC:8000/w3/lora/ | grep -o -E ">(fold$2.json|(tune$2_[-0-9e.]*|last$2)\.[01]\.pt)<" | tr -d '><' | xargs -I{} curl -sf -O http://$SRC:8000/w3/lora/{}
  cd /ssd/code/explore/vm && HF_HOME=/ssd/hf HF_HUB_OFFLINE=1 python3 -u deep.py lora /ssd/x /ssd/code/feats /ssd/code/feats/basis.npz /ssd/out $2 > /ssd/out/lora$2.log 2>&1
fi
