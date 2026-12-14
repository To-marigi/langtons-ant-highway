# PREREG_T2reflect.md §4：路線6を、セッションから切り離して回す。測り直し（out_rerun_stop）の終わりを待ってから始め、落ちたら保存済みの塊から再開する。
$ErrorActionPreference = 'Continue'
$root = Split-Path -Parent $PSScriptRoot
Set-Location $root
$env:PYTHONIOENCODING = 'utf-8'
$out = Join-Path $root 'paper4\out_t2reflect'
New-Item -ItemType Directory -Force $out | Out-Null
while (-not (Test-Path (Join-Path $root 'paper4\out_rerun_stop\launcher_done.flag'))) { Start-Sleep -Seconds 60 }
foreach ($step in 'screen', 'confirm') {
    $ok = $false
    for ($i = 0; $i -lt 30; $i++) {
        python paper4/t2reflect.py $step *>> (Join-Path $out "$step.stdout")
        if ($LASTEXITCODE -eq 0) { $ok = $true; break }
        if ($LASTEXITCODE -eq 1) { Add-Content (Join-Path $out 'run.log') "$step exit 1 (check violation or error): not restarting"; break }
        Add-Content (Join-Path $out 'run.log') "$step process exited with $LASTEXITCODE, restarting ($($i + 1))"
        Start-Sleep -Seconds 10
    }
    if (-not $ok) { break }
}
if (Test-Path (Join-Path $out 'confirm_done.flag')) { python paper4/t2reflect.py judge *> (Join-Path $out 'judge.stdout') }
New-Item -ItemType File -Force (Join-Path $out 'launcher_done.flag') | Out-Null
