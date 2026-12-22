#!/bin/bash
shutdown -h +360
mkdir -p /models && chmod 777 /models
pip uninstall -y torchaudio > /dev/null 2>&1
pip install -q -U timm transformers accelerate "huggingface_hub[hf_xet]" scipy > /tmp/pip.log 2>&1
touch /models/READY
