param(
    [Parameter(Mandatory = $true)]
    [string]$InputFile,

    [int]$Ranks = 1,

    [string]$RunRoot = "runs",

    [int]$OmpThreads = 4,

    [int]$MaxStepOverride = 0,

    [int]$DiagIntervalOverride = 0,

    [int]$MemoryLimitMB = 4096,

    [int]$PollSeconds = 5
)

$ErrorActionPreference = "Stop"
$env:OMP_NUM_THREADS = "$OmpThreads"

$resolvedInput = Resolve-Path -LiteralPath $InputFile
$caseName = [System.IO.Path]::GetFileNameWithoutExtension($resolvedInput.Path)
$runDir = Join-Path $RunRoot $caseName
New-Item -ItemType Directory -Force -Path $runDir | Out-Null
Copy-Item -LiteralPath $resolvedInput.Path -Destination (Join-Path $runDir "inputs") -Force
Copy-Item -LiteralPath "cross_sections" -Destination (Join-Path $runDir "cross_sections") -Recurse -Force

$warpx = Get-Command warpx.3d -ErrorAction SilentlyContinue
if (-not $warpx) {
    $warpx = Get-Command warpx.3d.exe -ErrorAction SilentlyContinue
}
if (-not $warpx) {
    $warpx = Get-Command warpx -ErrorAction SilentlyContinue
}
if (-not $warpx -and $env:CONDA_PREFIX) {
    $bin = Join-Path $env:CONDA_PREFIX "Library\bin"
    $match = Get-ChildItem -LiteralPath $bin -Filter "warpx.3d*.exe" -ErrorAction SilentlyContinue |
        Select-Object -First 1
    if ($match) {
        $warpx = [pscustomobject]@{ Source = $match.FullName }
    }
}
if (-not $warpx) {
    throw "WarpX 3D executable not found. Activate the warpx-rrea conda environment first."
}

Push-Location $runDir
try {
    $warpxArgs = @("inputs")
    if ($MaxStepOverride -gt 0) {
        $warpxArgs += "max_step=$MaxStepOverride"
    }
    if ($DiagIntervalOverride -gt 0) {
        $warpxArgs += "diag1.intervals=$DiagIntervalOverride"
        $warpxArgs += "screen.intervals=$DiagIntervalOverride"
    }

    if ($Ranks -gt 1) {
        $mpi = Get-Command mpirun -ErrorAction SilentlyContinue
        if (-not $mpi) {
            $mpi = Get-Command mpiexec -ErrorAction SilentlyContinue
        }
        if (-not $mpi) {
            throw "Ranks=$Ranks requested, but no mpirun/mpiexec was found."
        }
        & $mpi.Source -np $Ranks $warpx.Source @warpxArgs
    } elseif ($MemoryLimitMB -gt 0) {
        $stdout = Join-Path (Get-Location) "warpx_stdout.log"
        $stderr = Join-Path (Get-Location) "warpx_stderr.log"
        Remove-Item -LiteralPath $stdout, $stderr -Force -ErrorAction SilentlyContinue
        $process = Start-Process `
            -FilePath $warpx.Source `
            -ArgumentList $warpxArgs `
            -RedirectStandardOutput $stdout `
            -RedirectStandardError $stderr `
            -WindowStyle Hidden `
            -PassThru

        $peakMB = 0.0
        while (-not $process.HasExited) {
            Start-Sleep -Seconds $PollSeconds
            $process.Refresh()
            $workingSetMB = [math]::Round($process.WorkingSet64 / 1MB, 1)
            if ($workingSetMB -gt $peakMB) {
                $peakMB = $workingSetMB
            }
            if ($workingSetMB -gt $MemoryLimitMB) {
                Stop-Process -Id $process.Id -Force
                throw "WarpX exceeded memory limit: ${workingSetMB} MB > ${MemoryLimitMB} MB. Peak before stop: ${peakMB} MB."
            }
        }
        $process.WaitForExit()
        $process.Refresh()
        $exitCode = $process.ExitCode
        if ($null -eq $exitCode) {
            $exitCode = 0
        }
        Write-Host "WarpX exited with code $exitCode; peak working set ${peakMB} MB"
        if (Test-Path -LiteralPath $stdout) {
            Get-Content -LiteralPath $stdout -Tail 80
        }
        if ($exitCode -ne 0) {
            if (Test-Path -LiteralPath $stderr) {
                Get-Content -LiteralPath $stderr -Tail 80
            }
            throw "WarpX failed with exit code $exitCode"
        }
    } else {
        & $warpx.Source @warpxArgs
    }
} finally {
    Pop-Location
}
