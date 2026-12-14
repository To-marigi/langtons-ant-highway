# PREREG_T2spread.md §4：(b2) の計算を、セッションから切り離して回す。落ちたら保存済みの塊から再開する（最大 30 回）。
# 終了コード 1（V の不一致か補題の例外、またはコードの誤り）では再開しない。
$ErrorActionPreference = 'Continue'
$root = Split-Path -Parent $PSScriptRoot
Set-Location $root
$env:PYTHONIOENCODING = 'utf-8'
$out = Join-Path $root 'paper4\out_t2spread'
New-Item -ItemType Directory -Force $out | Out-Null
$ok = $false
for ($i = 0; $i -lt 30; $i++) {
    python paper4/t2spread.py run *>> (Join-Path $out 'run.stdout')
    if ($LASTEXITCODE -eq 0) { $ok = $true; break }
    if ($LASTEXITCODE -eq 1) { Add-Content (Join-Path $out 'run.log') "run exit 1 (check violation or error): not restarting"; break }
    Add-Content (Join-Path $out 'run.log') "run process exited with $LASTEXITCODE, restarting ($($i + 1))"
    Start-Sleep -Seconds 10
}
if ($ok) { python paper4/t2spread.py judge *> (Join-Path $out 'judge.stdout') }
New-Item -ItemType File -Force (Join-Path $out 'launcher_done.flag') | Out-Null
