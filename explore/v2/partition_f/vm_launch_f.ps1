# Phase 2 Stream 2C: Ephemeral CPU VM runner for Partition F staging + image-only QC gates.
# Requires active gcloud auth (`gcloud auth login`).
$ErrorActionPreference = "Stop"

$PROJECT = "agrosbio"
$ZONE = "us-central1-c"
$VM = "morphot-f-stage-cpu"
$SA = "784323310453-compute@developer.gserviceaccount.com"
$BASE = "C:\Users\Saxen\Documents\Codex\2026-12-16\new-chat\morphot_flow\explore\v2\partition_f"
$OUT = Join-Path $BASE "gates_raw"
$MANIFESTS = Join-Path $BASE "manifests"
New-Item -ItemType Directory -Force -Path $OUT, $MANIFESTS | Out-Null

# 1. Create On-Demand CPU VM with 180-min shutdown failsafe via startup-script file
Write-Host "[$(Get-Date -Format o)] Creating VM $VM..."
gcloud compute instances create $VM `
  --project=$PROJECT `
  --zone=$ZONE `
  --machine-type=e2-standard-8 `
  --boot-disk-size=150GB `
  --boot-disk-type=pd-balanced `
  --image-family=debian-12 `
  --image-project=debian-cloud `
  --service-account=$SA `
  --scopes=https://www.googleapis.com/auth/devstorage.read_write `
  --metadata-from-file="startup-script=$(Join-Path $BASE 'startup_f.sh')" `
  --quiet
if ($LASTEXITCODE -ne 0) { throw "VM create failed" }

try {
  # Wait for SSH readiness (retry up to 8 times)
  $ready = $false
  for ($i = 1; $i -le 8; $i++) {
    Start-Sleep -Seconds 15
    Write-Host "[$(Get-Date -Format o)] SSH readiness attempt $i..."
    gcloud compute ssh $VM --project=$PROJECT --zone=$ZONE --quiet --command="mkdir -p ~/f_work ~/f_out ~/geo_metadata"
    if ($LASTEXITCODE -eq 0) { $ready = $true; break }
  }
  if (-not $ready) { throw "SSH never became ready on $VM" }

  # 2. Upload scripts and GEO metadata files individually (avoids Windows pscp.exe --recurse issues)
  gcloud compute scp --project=$PROJECT --zone=$ZONE --quiet `
    (Join-Path $BASE "stage_and_gate_f.py") `
    "${VM}:stage_and_gate_f.py"
  if ($LASTEXITCODE -ne 0) { throw "scp stage_and_gate_f.py failed" }

  gcloud compute scp --project=$PROJECT --zone=$ZONE --quiet `
    (Join-Path $BASE "run_vm_f.sh") `
    "${VM}:run_vm_f.sh"
  if ($LASTEXITCODE -ne 0) { throw "scp run_vm_f.sh failed" }

  foreach ($mf in @("GSE335979_filelist.txt", "GSE335979_series_matrix.txt.gz", "GSE268014_filelist.txt", "GSE268014_series_matrix.txt.gz")) {
    gcloud compute scp --project=$PROJECT --zone=$ZONE --quiet `
      (Join-Path $BASE "geo_metadata\$mf") `
      "${VM}:geo_metadata/$mf"
    if ($LASTEXITCODE -ne 0) { throw "scp $mf failed" }
  }

  # 3. Run deps + F1 + F2 via run_vm_f.sh (strip CRLF just in case)
  Write-Host "[$(Get-Date -Format o)] Running run_vm_f.sh on $VM..."
  gcloud compute ssh $VM --project=$PROJECT --zone=$ZONE --quiet --command="sed -i 's/\r$//' ~/run_vm_f.sh && chmod +x ~/run_vm_f.sh && bash ~/run_vm_f.sh"
  if ($LASTEXITCODE -ne 0) { throw "run_vm_f.sh failed with exit code $LASTEXITCODE" }

  # 4. Download manifests, raw gate results, and logs back locally (relative paths for pscp.exe)
  gcloud compute scp --project=$PROJECT --zone=$ZONE --quiet `
    "${VM}:f_out/gse335979.json" `
    (Join-Path $MANIFESTS "gse335979.json")
  if ($LASTEXITCODE -ne 0) { throw "scp gse335979.json failed" }
  gcloud compute scp --project=$PROJECT --zone=$ZONE --quiet `
    "${VM}:f_out/gse268014.json" `
    (Join-Path $MANIFESTS "gse268014.json")
  if ($LASTEXITCODE -ne 0) { throw "scp gse268014.json failed" }
  gcloud compute scp --project=$PROJECT --zone=$ZONE --quiet `
    "${VM}:f_out/raw_f1_gse335979.json" `
    (Join-Path $OUT "raw_f1_gse335979.json")
  if ($LASTEXITCODE -ne 0) { throw "scp raw_f1_gse335979.json failed" }
  gcloud compute scp --project=$PROJECT --zone=$ZONE --quiet `
    "${VM}:f_out/raw_f2_gse268014.json" `
    (Join-Path $OUT "raw_f2_gse268014.json")
  if ($LASTEXITCODE -ne 0) { throw "scp raw_f2_gse268014.json failed" }
  gcloud compute scp --project=$PROJECT --zone=$ZONE --quiet `
    "${VM}:f_out/run_f1.log" `
    (Join-Path $OUT "run_f1.log")
  gcloud compute scp --project=$PROJECT --zone=$ZONE --quiet `
    "${VM}:f_out/run_f2.log" `
    (Join-Path $OUT "run_f2.log")
}
finally {
  # 5. Always delete VM and disks, then verify 0 morphot-f-* VMs/disks remain
  Write-Host "[$(Get-Date -Format o)] Deleting VM $VM..."
  gcloud compute instances delete $VM --project=$PROJECT --zone=$ZONE --delete-disks=all --quiet
  Write-Host "Remaining morphot-f-* VMs:"
  gcloud compute instances list --project=$PROJECT --filter="name~'^morphot-f-'" --format="table(name,zone,status)"
  Write-Host "Remaining morphot-f-* disks:"
  gcloud compute disks list --project=$PROJECT --filter="name~'^morphot-f-'" --format="table(name,zone,sizeGb)"
}

# 6. Build combined gates_f_results.json and GATES_F_SUMMARY.md locally
Write-Host "[$(Get-Date -Format o)] Building combined gates_f_results.json and GATES_F_SUMMARY.md..."
python (Join-Path $BASE "build_gates_f_report.py") `
  --raw-f1 (Join-Path $OUT "raw_f1_gse335979.json") `
  --raw-f2 (Join-Path $OUT "raw_f2_gse268014.json") `
  --out-json (Join-Path $BASE "gates_f_results.json") `
  --out-md (Join-Path $BASE "GATES_F_SUMMARY.md")
if ($LASTEXITCODE -ne 0) { throw "build_gates_f_report.py failed" }
Write-Host "[$(Get-Date -Format o)] DONE!"
