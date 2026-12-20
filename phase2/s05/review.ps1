# Launch the original or expansion review without the private scoring key.
param([ValidateSet("original","expansion")][string]$Cohort = "original")
$ErrorActionPreference = "Stop"
Push-Location (Resolve-Path (Join-Path $PSScriptRoot "../.."))
try {
    if ($Cohort -eq "expansion") {
        .\run.ps1 python -m phase2.production.registration.gui --csv local/phase2/s05/tma5_review/review.csv --overlays-dir local/phase2/s05/tma5_review/overlays
    } else {
        .\run.ps1 python -m phase2.production.registration.gui
    }
} finally {
    Pop-Location
}
