& python -B (Join-Path $PSScriptRoot 'queue_f.py') run
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
& python -B (Join-Path $PSScriptRoot 'finalize_f.py')
exit $LASTEXITCODE
