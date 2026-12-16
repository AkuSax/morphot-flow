$ErrorActionPreference = 'Stop'
$python = $env:MORPH_PYTHON
if (!$python) {
    $python = Join-Path $env:USERPROFILE 'anaconda3\envs\cpgpt\python.exe'
    if (!(Test-Path -LiteralPath $python)) { $python = (Get-Command python -ErrorAction Stop).Source }
}
$prefix = Split-Path -Parent $python
$oldPath = $env:PATH
Push-Location $PSScriptRoot
try {
    $env:PATH = "$prefix;$prefix\Library\bin;$oldPath"
    if (!$args.Count) { & $python -B -m tools.project status }
    elseif ($args[0] -eq 'test') { & $python -B -m unittest discover -s tests -p 'test_*.py' }
    elseif ($args[0] -eq 'python') { & $python -B @($args | Select-Object -Skip 1) }
    else { & $python -B -m tools.project @args }
    $code = $LASTEXITCODE
} finally {
    Pop-Location
    $env:PATH = $oldPath
}
exit $code
