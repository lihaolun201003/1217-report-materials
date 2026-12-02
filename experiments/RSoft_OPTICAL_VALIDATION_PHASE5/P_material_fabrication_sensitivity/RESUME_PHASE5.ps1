param(
    [ValidateSet('all','straight','bend','layer')][string]$Group = 'all',
    [ValidateSet(1,2)][int]$MaxWorkers = 2
)
& python -B (Join-Path $PSScriptRoot 'queue_p.py') resume $Group --max-workers $MaxWorkers
exit $LASTEXITCODE
