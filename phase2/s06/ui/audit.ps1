# Launch the s06 blinded registration audit (human review of Xenium overlays).
#
#   .\phase2\s06\ui\audit.ps1                    # reduced audit (runs the tutorial first if not done)
#   .\phase2\s06\ui\audit.ps1 -Mode full
#   .\phase2\s06\ui\audit.ps1 -Mode targeted
#   .\phase2\s06\ui\audit.ps1 -Mode tutorial     # practice examples only
#
# Run from anywhere; the script moves to the repository root and uses .\run.ps1 (same Python environment).
# The app checks the queue against the coordinator's build receipt before it opens.
param(
    [string]$Mode = 'reduced'
)

$ErrorActionPreference = 'Stop'

if ($Mode -ne 'tutorial' -and $Mode -notmatch '^[a-z]+$') {
    [Console]::Error.WriteLine("Mode must be 'tutorial' or a lower-case queue name such as reduced, full, targeted.")
    exit 2
}

$repoRoot = Resolve-Path (Join-Path $PSScriptRoot '..\..\..')
Push-Location $repoRoot
try {
    $pyArgs = @('-m', 'phase2.s06.ui.app', '--mode', $Mode)
    & .\run.ps1 python @pyArgs
    $code = $LASTEXITCODE
} finally {
    Pop-Location
}
exit $code
