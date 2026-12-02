param([string[]]$Batch = @('pilot'), [ValidateSet(1,2)][int]$Width = 2, [ValidateSet(2,4,8)][int]$Threads = 2)
& python -B -u (Join-Path $PSScriptRoot 'native_k.py') 'resume' @Batch --width $Width --threads $Threads
exit $LASTEXITCODE
