# PREREG_fragsearch.md §3.3 の局所探索を、セッションから切り離して回す。落ちたら同じ n をチェックポイントから再開する。
$ErrorActionPreference = 'Continue'
$root = Split-Path -Parent $PSScriptRoot
Set-Location $root
$out = if ($env:FRAGSEARCH_OUT) { $env:FRAGSEARCH_OUT } else { Join-Path $root 'paper4\out_fragsearch' }
foreach ($n in 7, 9, 11, 15) {
    for ($i = 0; $i -lt 20; $i++) {
        python paper4/fragsearch.py anneal $n *>> (Join-Path $out "anneal_$n.stdout")
        if ($LASTEXITCODE -eq 0) { break }
        Add-Content (Join-Path $out 'anneal.log') "n=$n : process exited with $LASTEXITCODE, restarting ($($i + 1))"
        Start-Sleep -Seconds 10
    }
}
New-Item -ItemType File -Force (Join-Path $out 'anneal_done.flag') | Out-Null
