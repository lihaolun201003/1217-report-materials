$ErrorActionPreference = 'Stop'
& python -X utf8 -B (Join-Path $PSScriptRoot 'run_n.py') 'resume'
exit $LASTEXITCODE
