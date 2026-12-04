$ErrorActionPreference = 'Stop'
& python -B (Join-Path $PSScriptRoot 'build_budget.py')
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
& python -B (Join-Path $PSScriptRoot 'verify_budget.py')
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
& python -B (Join-Path $PSScriptRoot 'finalize_m.py')
exit $LASTEXITCODE
