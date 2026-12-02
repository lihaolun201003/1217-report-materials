param([Parameter(Mandatory=$true)][ValidateSet('run','pause','stop')][string]$State)
$ErrorActionPreference = 'Stop'
$dest = Join-Path $PSScriptRoot 'queue_control.txt'
$temporary = Join-Path $PSScriptRoot ("queue_control." + [Guid]::NewGuid().ToString("N") + ".tmp")
[IO.File]::WriteAllText($temporary, $State, [Text.Encoding]::ASCII)
if ([IO.File]::Exists($dest)) {
    [IO.File]::Replace($temporary, $dest, $null)
} else {
    [IO.File]::Move($temporary, $dest)
}
Write-Output ("M queue request: " + $State)
exit 0
