param([ValidateSet('all','pair','fill','triple','real','bpm','match')][string]$Group = 'all', [switch]$Pilot)
$runner = Join-Path $PSScriptRoot 'fem/native_l.py'
if ($Pilot) {
    & python -B -u $runner resume --pilot
    exit $LASTEXITCODE
}
$groups = if ($Group -eq 'all') { @('pair','triple','real','bpm','fill','match') } else { @($Group) }
$action = 'resume'
$overall = 0
foreach ($item in $groups) {
    if ($item -eq 'pair') {
        & python -B -u $runner $action
        $queueFile = 'queue.json'
    } else {
        & python -B -u $runner $action ('--' + $item)
        $queueFile = $item + '_queue.json'
    }
    $code = $LASTEXITCODE
    if ($code -ne 0) {
        $queuePath = Join-Path (Join-Path $PSScriptRoot 'fem') $queueFile
        if ($code -ne 2 -or !(Test-Path -LiteralPath $queuePath)) { exit $code }
        $state = Get-Content -Raw -LiteralPath $queuePath | ConvertFrom-Json
        if ($state.status -ne 'batch_exited_with_failures') { exit $code }
        $overall = 2
    }
    $action = 'run'
}
exit $overall