#!/bin/bash
# Extra encoder machine: private address of the data machine is in metadata "src", its jobs in "jobs".
shutdown -h +150
M=http://metadata.google.internal/computeMetadata/v1/instance/attributes
SRC=$(curl -s -H Metadata-Flavor:Google $M/src); JOBS=$(curl -s -H Metadata-Flavor:Google $M/jobs)
mkfs.ext4 -q -F /dev/disk/by-id/google-local-nvme-ssd-0; mkdir -p /ssd && mount /dev/disk/by-id/google-local-nvme-ssd-0 /ssd
pip uninstall -y torchaudio > /dev/null 2>&1
pip install -q -U timm transformers accelerate "huggingface_hub[hf_xet]" scipy > /tmp/pip.log 2>&1 &
mkdir -p /ssd/x /ssd/f /ssd/hf && cd /ssd/x
(cd /ssd/f && nohup python3 -m http.server 8000 > /dev/null 2>&1 &)     # the data machine copies each result as it lands
curl -s http://$SRC:8000/hf.tar | tar x -C /ssd &
curl -s http://$SRC:8000/x/ | grep -o '>[A-Z0-9]*\.done<' | tr -d '><' | sed 's/.done//' | xargs -P 6 -I{} sh -c "curl -sf --retry 3 -O http://$SRC:8000/x/{}.56.npy && touch {}.done"
wait
curl -s http://$SRC:8000/embed.py > /ssd/embed.py
echo "$(ls *.done | wc -l) sections here"
cd /ssd && HF_HOME=/ssd/hf HF_HUB_OFFLINE=1 python3 /ssd/embed.py /ssd/x /ssd/f $JOBS > /ssd/embed.log 2>&1 && touch /ssd/f/FINISHED
