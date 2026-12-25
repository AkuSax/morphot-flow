#!/bin/bash
# Startup script of the ephemeral CPU machine morphot-alloc-cpu (e2-standard-16, Debian 12). Inputs are read from the
# saved Priority 1 / Priority 2 prefixes; everything written goes to experiments/allocation_audit/.
set -euo pipefail
ROOT=gs://agrosbio-morphot-data/experiments
B=$ROOT/allocation_audit
export HOME=/root ALLOC_DATA=/ssd/alloc PYTHONDONTWRITEBYTECODE=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
mkdir -p /ssd/code /ssd/log /ssd/alloc/p1 /ssd/alloc/p2 /ssd/alloc/work
exec > >(tee -a /ssd/log/run.log) 2>&1
cloud(){ gcloud --project=agrosbio storage "$@"; }
status(){ echo "STAGE $1 $(date -u +%FT%TZ)"; cloud cp -q /ssd/log/run.log $B/logs/run.log || true; }
trap 'echo FAILED line $LINENO; cloud cp -q /ssd/log/run.log $B/logs/run.log; echo FAILED | cloud cp - $B/logs/STATE' ERR

status start
echo RUNNING | cloud cp - $B/logs/STATE
if [ ! -x /ssd/env/bin/python ]; then
  apt-get -o Acquire::Retries=3 update -qq
  apt-get -o DPkg::Lock::Timeout=120 install -y -qq python3-venv
  python3 -m venv /ssd/env
  /ssd/env/bin/pip install -q numpy==2.2.6 scipy==1.15.3 pyyaml==6.0.2 pytest==9.2.0 mpmath==1.3.0
fi
source /ssd/env/bin/activate
cd /ssd/code
cloud cp -q $B/code/code.tgz . && tar xzf code.tgz
status code

P1=$ROOT/density_decomp
cloud cp -q -r $P1/spots $P1/molf $P1/ridge $P1/features /ssd/alloc/p1/
cloud cp -q $P1/logs/sections.json /ssd/alloc/p1/
curl -fsSL https://raw.githubusercontent.com/susuhu/MoLF/a59ed24c67f91d7dd1ac912b634f18a6152f2167/data/Hallmark/Hallmark_n_HVG50_genes.yaml -o /ssd/alloc/p1/genes.yaml
status p1-inputs

cd /ssd/code/v2/allocation_audit
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
# the Priority 1 inputs must be byte-identical to the ones its frozen results were computed from
python - <<'EOF'
import gzip, hashlib, json
import data as X
ref = json.load(gzip.open(X.V2 / "density_decomp" / "halves.json.gz"))
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
assert digest(X.P1 / "genes.yaml") == ref["vocabulary"]
assert X.p1_meta() == ref["metadata"]
n = 0
for i, s in ref["sections"].items():
    for name, expected in s["hashes"].items():
        if not name.startswith("strict/"):
            assert digest(X.P1 / name) == expected, name
            n += 1
print("verified P1 inputs", n)
EOF
status p1-verified

# Priority 2: only the primary sections of the four cohorts
SEC=$ROOT/visium_prospective/run/sections
python - <<'EOF' > /ssd/code/p2_ids.txt
import data as X
for s in X.C2.sections():
    if s["role"] == "primary":
        print(s["sid"])
EOF
while read -r sid; do
  mkdir -p /ssd/alloc/p2/$sid
  cloud cp -q $SEC/$sid/{units.npz,molf.npz,nuclei.npz,meta.json,score.json,features.npy} /ssd/alloc/p2/$sid/
done < /ssd/code/p2_ids.txt
status p2-inputs
# manifest of every object read (name, bytes, md5)
{ cloud ls -l -r $P1/spots $P1/molf $P1/ridge $P1/features $P1/logs/sections.json
  while read -r sid; do cloud ls -l $SEC/$sid/{units.npz,molf.npz,nuclei.npz,meta.json,score.json,features.npy}; done < /ssd/code/p2_ids.txt; } \
  | grep -E 'gs://' | grep -vE '^TOTAL|:$' > inputs_manifest.txt
wc -l inputs_manifest.txt

OPENBLAS_NUM_THREADS=16 OMP_NUM_THREADS=16 python prep.py ridge
status ridge
python prep.py aux
status aux
python prep.py p2
status p2-a4
python yield_swap_and_thinning.py calib 16
status calib
python yield_swap_and_thinning.py score 12
status score
python aggregate.py
cp /ssd/alloc/work/results.json /ssd/alloc/work/tables.md .
status aggregate
python -m pytest -q -p no:cacheprovider test_allocation_audit.py | tee /ssd/log/pytest.log
status tests

cloud cp -q results.json tables.md inputs_manifest.txt /ssd/log/pytest.log $B/outputs/
tar czf /ssd/log/work.tgz -C /ssd/alloc/work sections calib temperatures.json p1_nested_record.json
cloud cp -q /ssd/log/work.tgz $B/outputs/
status done
echo DONE | cloud cp - $B/logs/STATE
