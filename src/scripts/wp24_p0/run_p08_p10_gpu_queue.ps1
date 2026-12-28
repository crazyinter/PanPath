$ErrorActionPreference = 'Continue'
$root = 'G:\DoubaoData\chats\2026-12-17\PanPath'
$scriptDir = Join-Path $root 'src\scripts\wp24_p0'
$logDir = Join-Path $root 'data\05_results\wp24_p0_controls\logs'
New-Item -ItemType Directory -Force -Path $logDir | Out-Null
$py = 'C:\Users\Admin\.conda\envs\torch\python.exe'

Set-Location $scriptDir
$env:PYTHONPATH = $scriptDir
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'

"=== P08 GPU queue start $(Get-Date -Format o) ===" | Tee-Object -FilePath (Join-Path $logDir 'p08_p10_gpu_queue.log') -Append
& $py (Join-Path $scriptDir 'p0_8_gpu.py') *>&1 | Tee-Object -FilePath (Join-Path $logDir 'p0_8_gpu_console.log') -Append
$p08Code = $LASTEXITCODE
"P08 exit=$p08Code $(Get-Date -Format o)" | Tee-Object -FilePath (Join-Path $logDir 'p08_p10_gpu_queue.log') -Append

if ($p08Code -eq 0) {
    & $py (Join-Path $scriptDir 'p0_10_gpu.py') *>&1 | Tee-Object -FilePath (Join-Path $logDir 'p0_10_gpu_console.log') -Append
    "P10 exit=$LASTEXITCODE $(Get-Date -Format o)" | Tee-Object -FilePath (Join-Path $logDir 'p08_p10_gpu_queue.log') -Append
} else {
    "Skip P10 because P08 failed." | Tee-Object -FilePath (Join-Path $logDir 'p08_p10_gpu_queue.log') -Append
}
"=== queue end $(Get-Date -Format o) ===" | Tee-Object -FilePath (Join-Path $logDir 'p08_p10_gpu_queue.log') -Append
