# PREREG_rerun_stop.md §4：測り直しを、セッションから切り離して回す。落ちたら保存済みの塊から再開する。
$ErrorActionPreference = 'Continue'
$root = Split-Path -Parent $PSScriptRoot
Set-Location $root
$env:PYTHONIOENCODING = 'utf-8'
$out = Join-Path $root 'paper4\out_rerun_stop'
New-Item -ItemType Directory -Force $out | Out-Null
for ($i = 0; $i -lt 30; $i++) {
    python paper4/rerun_stop.py run *>> (Join-Path $out 'run.stdout')
    if ($LASTEXITCODE -eq 0 -and (Test-Path (Join-Path $out 'run_done.flag'))) { break }
    if ($LASTEXITCODE -eq 1) { Add-Content (Join-Path $out 'run.log') "exit 1 (consistency violation or error): not restarting"; break }
    Add-Content (Join-Path $out 'run.log') "process exited with $LASTEXITCODE, restarting ($($i + 1))"
    Start-Sleep -Seconds 10
}
if (Test-Path (Join-Path $out 'run_done.flag')) { python paper4/rerun_stop.py report *> (Join-Path $out 'report.stdout') }
New-Item -ItemType File -Force (Join-Path $out 'launcher_done.flag') | Out-Null
