#!/bin/bash
# bash vm_run.sh ID [ID ...]     raw files -> spots -> features -> MoLF, section by section; raw files of a section are removed when it is done
cd /ssd/code; B=gs://agrosbio-morphot-data; export HF_HOME=/ssd/hf HF_HUB_OFFLINE=1
python3 - > /ssd/files.txt <<'P'
import json
M = {m["id"]: m for m in json.load(open("/ssd/stored/manifest.json"))}
A = {r["id"]: r for r in json.load(open("/ssd/stored/a1_manifest.json"))["retained_sections"] if r["sets"] == "external (gate keep)"}
import os; os.makedirs("/ssd/p1", exist_ok=True)
json.dump({i: dict(id=i, study=r["study"], donor=r["donor"], slide=r["glass_slide_key"]) for i, r in A.items()}, open("/ssd/p1/sections.json", "w"))
import hashlib, re
def name(u): return hashlib.md5(json.dumps(u).encode()).hexdigest()[:10] + "_" + re.sub(r"[^A-Za-z0-9.]+", "-", (u[2] if isinstance(u, list) else u).split("/")[-1])[-70:]
for i in A: print(i, json.load(open(f"/ssd/stored/align/{i}.align.json"))["image"][5:], name(M[i]["tx"]))
P
rm -f /ssd/BUILD_DONE; python3 vm_gpu.py "$@" > /ssd/gpu.log 2>&1 &
for i in "$@"; do
  [ -f /ssd/p1/spots/$i.json ] && continue
  if [[ $i == NH* ]]; then while [ ! -f /ssd/KIDNEY ] && pgrep -f vm_kidney.sh > /dev/null; do sleep 5; done; [ -f /ssd/KIDNEY ] || { echo "NO KIDNEY IMAGE $i"; continue; }; fi
  read _ IMG SRC < <(grep "^$i " /ssd/files.txt); mkdir -p /ssd/raw/new/$i
  [ -f /ssd/raw/$IMG ] || gcloud storage cp -q $B/b_data/raw/$IMG /ssd/raw/$IMG
  if [[ $i == NH* ]]; then gcloud storage cp -q $B/b_data/raw/src/$SRC /ssd/raw/new/$i/tx.parquet; else gcloud storage cp -q $B/b_data/raw/new/$i/tx.parquet /ssd/raw/new/$i/tx.parquet; fi
  python3 vm_build.py $i || echo "FAILED $i"
  rm -f /ssd/raw/new/$i/tx.parquet
done
touch /ssd/BUILD_DONE; wait
echo RUN DONE; touch /ssd/RUN_DONE
