param([ValidateSet("pilot","event581","independent","launch_control")][string]$Batch = "event581",[ValidateSet(1,2)][int]$Width = 2)
& python -B -u (Join-Path $PSScriptRoot "native_j.py") "resume" $Batch --width $Width
exit $LASTEXITCODE
