param([ValidateSet('all','native','derived')][string]$Scope = 'all')
& python -B (Join-Path $PSScriptRoot 'run_e.py') $Scope --resume
exit $LASTEXITCODE
