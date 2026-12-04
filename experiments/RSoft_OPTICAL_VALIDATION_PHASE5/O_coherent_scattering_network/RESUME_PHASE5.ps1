$ErrorActionPreference = 'Stop'
if ((Test-Path -LiteralPath (Join-Path $PSScriptRoot 'O_closeout.json')) -and
    (Test-Path -LiteralPath (Join-Path $PSScriptRoot 'checkpoint.json'))) {
    $state = Get-Content -Raw -LiteralPath (Join-Path $PSScriptRoot 'checkpoint.json') | ConvertFrom-Json
    if ($state.status -eq 'verified_local_coherent_candidates_full_board_withheld') {
        & python -X utf8 -B (Join-Path $PSScriptRoot 'verify_o.py')
        exit $LASTEXITCODE
    }
}
& python -X utf8 -B (Join-Path $PSScriptRoot 'run_o.py') 'resume'
exit $LASTEXITCODE
