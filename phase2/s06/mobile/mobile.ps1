# Start the phone version of the s06 overlay audit.
#
#   .\phase2\s06\mobile\mobile.ps1              # prints a URL and access code; open it on your phone
#   .\phase2\s06\mobile\mobile.ps1 -Port 8800
#   .\phase2\s06\mobile\mobile.ps1 -NewCode     # replace the access code
#
# The phone and this computer must be on the same Wi-Fi. Answers are written to the same response
# log as phase2\s06\ui\audit.ps1, so you can switch between phone and desktop (not both at once).
param(
    [int]$Port = 8765,
    [switch]$NewCode
)

$ErrorActionPreference = 'Stop'
$repoRoot = Resolve-Path (Join-Path $PSScriptRoot '..\..\..')
Push-Location $repoRoot
try {
    $pyArgs = @('-m', 'phase2.s06.mobile.server', '--port', $Port)
    if ($NewCode) { $pyArgs += '--new-code' }
    & .\run.ps1 python @pyArgs
    $code = $LASTEXITCODE
} finally {
    Pop-Location
}
exit $code
