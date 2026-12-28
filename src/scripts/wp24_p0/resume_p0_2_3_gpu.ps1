# Resumable P0-2/P0-3 GPU runner and aggregator.
# Completed NPZ units are skipped automatically; safe to rerun after reboot.

$ErrorActionPreference = "Stop"

$Root = "G:\DoubaoData\chats\2026-12-17\PanPath"
$Python = "C:\Users\Admin\.conda\envs\torch\python.exe"
$ScriptDir = Join-Path $Root "src\scripts\wp24_p0"

$already = Get-CimInstance Win32_Process -Filter "Name='python.exe'" -ErrorAction SilentlyContinue |
    Where-Object { $_.CommandLine -match "p0_2_3_gpu\.py" }
if ($already) {
    Write-Host "P0-2/3 GPU runner is already active (PID: $($already.ProcessId -join ', '))."
    exit 0
}

$env:PANPATH_ROOT = $Root
$env:PYTHONWARNINGS = "ignore"

Write-Host "[$(Get-Date -Format 'yyyy-MM-dd HH:mm:ss')] Starting/resuming P0-2/3 GPU controls..."
& $Python (Join-Path $ScriptDir "p0_2_3_gpu.py")
if ($LASTEXITCODE -ne 0) {
    throw "P0-2/3 GPU runner failed with exit code $LASTEXITCODE"
}

Write-Host "[$(Get-Date -Format 'yyyy-MM-dd HH:mm:ss')] Aggregating P0-2/3 results..."
& $Python (Join-Path $ScriptDir "p0_2_3_aggregate.py")
if ($LASTEXITCODE -ne 0) {
    throw "P0-2/3 aggregator failed with exit code $LASTEXITCODE"
}

Write-Host "P0-2/3 complete."
