# Resumable R8 P0 compute queue: P0-7 -> P0-8 -> P0-10.
# Each Python script checkpoints per prediction unit; rerunning this file skips
# completed NPZ files. Logs are appended under wp24_p0_controls/logs.
$ErrorActionPreference = "Continue"

$Root = "G:\DoubaoData\chats\2026-12-17\PanPath"
$Py = "C:\Users\Admin\AppData\Local\Doubao\User Data\sandbox_runtime\bases\443d029cf52a32ab98529bf54f395ce1\python\python.exe"
$ScriptDir = Join-Path $Root "src\scripts\wp24_p0"
$LogDir = Join-Path $Root "data\05_results\wp24_p0_controls\logs"
New-Item -ItemType Directory -Force -Path $LogDir | Out-Null
$QueueLog = Join-Path $LogDir "r8_compute_queue.log"
$env:PANPATH_ROOT = $Root
$env:PYTHONPATH = $ScriptDir

function Write-QueueLog([string]$Message) {
    $line = "{0} {1}" -f (Get-Date -Format "yyyy-MM-dd HH:mm:ss"), $Message
    Add-Content -LiteralPath $QueueLog -Value $line -Encoding UTF8
}

function Wait-ExistingP07 {
    while ($true) {
        $procs = Get-CimInstance Win32_Process -ErrorAction SilentlyContinue |
            Where-Object { $_.CommandLine -like "*p0_7_canonical_retrain.py*" -and $_.ProcessId -ne $PID }
        if (-not $procs) { break }
        Write-QueueLog ("Waiting for existing P0-7 PID(s): " + (($procs.ProcessId) -join ","))
        Start-Sleep -Seconds 60
    }
}

function Run-Step([string]$Name, [string[]]$Arguments) {
    Write-QueueLog "START $Name $($Arguments -join ' ')"
    $out = Join-Path $LogDir "$Name.stdout.log"
    $err = Join-Path $LogDir "$Name.stderr.log"
    $p = Start-Process -FilePath $Py -ArgumentList $Arguments -WorkingDirectory $ScriptDir `
        -NoNewWindow -Wait -PassThru -RedirectStandardOutput $out -RedirectStandardError $err
    Write-QueueLog "END $Name exit=$($p.ExitCode)"
    if ($p.ExitCode -ne 0) {
        Write-QueueLog "FAIL $Name; queue stopped. Fix error and rerun this script; completed units are skipped."
        exit $p.ExitCode
    }
}

Write-QueueLog "QUEUE BEGIN root=$Root"
Wait-ExistingP07
Run-Step "p0_7_canonical_retrain" @("p0_7_canonical_retrain.py", "--workers", "8")
Run-Step "p0_8_within_fold_selection" @("p0_8_within_fold_selection.py", "--workers", "6")
Run-Step "p0_10_shell_cloud_condition" @("p0_10_shell_cloud_condition.py")
Write-QueueLog "QUEUE DONE"
