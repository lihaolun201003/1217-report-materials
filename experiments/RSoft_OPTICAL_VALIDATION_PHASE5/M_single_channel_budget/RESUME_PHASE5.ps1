$ErrorActionPreference = 'Stop'
& (Join-Path $PSScriptRoot 'set_m_control.ps1') 'run'
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
& (Join-Path $PSScriptRoot 'RUN_PHASE5.ps1')
exit $LASTEXITCODE
