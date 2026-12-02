param(
    [ValidateSet('run','resume')][string]$Action = 'run',
    [ValidateSet('all','plan','pilot','refine','screen','aggregate')][string]$Group = 'all'
)
$ErrorActionPreference = 'Stop'
$geometry = Join-Path $PSScriptRoot 'planar_structure_geometry.json'
if ($Group -eq 'aggregate') {
    & python -B (Join-Path $PSScriptRoot 'report_c.py')
    exit $LASTEXITCODE
}
if ($Group -eq 'plan' -or -not (Test-Path -LiteralPath $geometry)) {
    & python -B (Join-Path $PSScriptRoot 'geometry_c.py')
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
}
$parsed = Get-Content -LiteralPath $geometry -Raw | ConvertFrom-Json
if ($Group -eq 'plan' -or -not $parsed.additional_real_samples) {
    & python -B (Join-Path $PSScriptRoot 'extend_c.py') 'geometry'
    if ($LASTEXITCODE -ne 0 -or $Group -eq 'plan') { exit $LASTEXITCODE }
}
& python -B -u (Join-Path $PSScriptRoot 'solve_c.py') $Action $Group
if ($LASTEXITCODE -ne 0 -or $Group -ne 'all') { exit $LASTEXITCODE }
& python -B -u (Join-Path $PSScriptRoot 'extend_c.py') 'run'
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
& python -B (Join-Path $PSScriptRoot 'report_c.py')
exit $LASTEXITCODE
