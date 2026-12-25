#!/bin/bash
cd /ssd/code; export HF_HOME=/ssd/hf HF_HUB_OFFLINE=1
time python3 vm_gpu.py "$@" && time python3 vm_ridge.py && time python3 vm_eval.py
touch /ssd/PILOT_DONE
