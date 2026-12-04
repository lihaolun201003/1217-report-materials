$ErrorActionPreference = 'Stop'
& python -X utf8 -B (Join-Path $PSScriptRoot 'run_o.py') 'status'
exit $LASTEXITCODE
