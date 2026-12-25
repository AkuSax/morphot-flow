#!/bin/bash
# bash gpu_create.sh N [ZONE]   one spot A100 40 GB worker named morphot-b-gpuN
export CLOUDSDK_PYTHON_SITEPACKAGES=0
cd "$(dirname "$0")"
gcloud compute instances create morphot-b-gpu$1 --project=agrosbio --zone=${2:-us-central1-c} --machine-type=a2-highgpu-1g --maintenance-policy=TERMINATE \
 --provisioning-model=SPOT --instance-termination-action=DELETE --local-ssd=interface=NVME --no-service-account --no-scopes \
 --image-family=pytorch-2-9-cu129-ubuntu-2204-nvidia-580 --image-project=deeplearning-platform-release --boot-disk-size=120GB --boot-disk-type=pd-balanced \
 --metadata=install-nvidia-driver=True,src=10.128.15.236 --metadata-from-file=startup-script=gpu_start.sh
