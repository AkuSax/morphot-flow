#!/bin/bash
shutdown -h +90
mkdir -p /ssd/{code,p2_cache/sections,work/p2,logs}
chmod -R 777 /ssd
exec > /ssd/startup.log 2>&1
set -x
apt-get update -qq && apt-get install -y -qq python3-pip > /dev/null 2>&1
pip3 install -q numpy scipy scikit-learn pandas pyyaml
B=gs://agrosbio-morphot-data
gcloud storage cp -q "$B/experiments/stpath_multibackbone/code/*" /ssd/code/
cp -f /ssd/code/gene_strata.json /ssd/gene_strata.json
gcloud storage cp -q -r "$B/experiments/visium_prospective/run/sections/*" /ssd/p2_cache/sections/ &
gcloud storage cp -q -r "$B/experiments/stpath_multibackbone/p2/*" /ssd/work/p2/ &
wait
chmod -R 777 /ssd
touch /ssd/READY
