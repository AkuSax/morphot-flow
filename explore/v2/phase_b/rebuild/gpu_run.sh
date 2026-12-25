#!/bin/bash
# Start or restart the two workers of a GPU machine with the current code on the data disk. Run as root.
pkill -f '[_]worker.py'; pkill -f '[g]pu_loop'; sleep 2
mkdir -p /ssd/code && cp -r /data/code/. /ssd/code/
/ssd/sd/bin/python -c 'import pkg_resources' 2>/dev/null || HOME=/root /opt/uv/uv pip install -q -p /ssd/sd/bin/python "setuptools<80"
export HF_HOME=/ssd/hf HF_HUB_OFFLINE=1 PB_DATA=/data OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2
cd /ssd/code/rebuild
export L=$(ls -d /ssd/sd/lib/python3.11/site-packages/nvidia/*/lib | tr '\n' ':')
nohup setsid bash -c 'exec -a gpu_loop_n bash -c "while [ ! -f /data/q/STOP ]; do LD_LIBRARY_PATH=$L PYTHONPATH=. /ssd/sd/bin/python -u nuclei_worker.py >> /ssd/nuclei.log 2>&1; sleep 30; done"' > /dev/null 2>&1 < /dev/null &
nohup setsid bash -c 'exec -a gpu_loop_e bash -c "while [ ! -f /data/q/STOP ]; do PYTHONPATH=. python3 -u embed_worker.py >> /ssd/embed.log 2>&1; sleep 30; done"' > /dev/null 2>&1 < /dev/null &
