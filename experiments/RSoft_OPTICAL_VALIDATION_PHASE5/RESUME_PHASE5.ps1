param([ValidateSet('all','board','verify')][string]$Group = 'all')
& python -X utf8 -B (Join-Path $PSScriptRoot 'scripts/q_scheduler.py') 'resume' $Group
exit $LASTEXITCODE
