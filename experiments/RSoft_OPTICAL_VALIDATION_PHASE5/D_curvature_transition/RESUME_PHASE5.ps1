param([ValidateRange(1,2)][int]$Workers=2)
& python -B (Join-Path $PSScriptRoot 'scheduler_d.py') 'resume' '--workers' $Workers
exit $LASTEXITCODE
