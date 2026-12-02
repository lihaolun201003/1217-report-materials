$path = Join-Path (Split-Path $PSScriptRoot -Parent) 'checkpoint.json'
(Get-Content -Encoding UTF8 $path -Raw | ConvertFrom-Json).task_E | ConvertTo-Json -Depth 12
