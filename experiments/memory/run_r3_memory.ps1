# Cold-process process-tree peak working set measurement for R2 solvers on MATLAB R2026b.
# Sums WorkingSet64 over the launcher PID and all descendant MATLAB processes.
# Usage: powershell -ExecutionPolicy Bypass -File experiments\memory\run_r3_memory.ps1

$matlab = if ($env:MATLAB_EXE) { $env:MATLAB_EXE } else { 'matlab' }
$rootDir = Split-Path -Parent (Split-Path -Parent $PSScriptRoot)
$srcDir = Join-Path $rootDir 'src'
$resultsDir = Join-Path (Join-Path $rootDir 'data') 'results'
if (-not (Test-Path $resultsDir)) { New-Item -ItemType Directory -Path $resultsDir | Out-Null }
$outCsv = Join-Path $resultsDir 'r3_memory.csv'

"l,m,method,baseline_mib,peak_mib,delta_mib,elapsed_s,exit_code" | Set-Content $outCsv

$configs = @(
    @{l=320; m=256},
    @{l=640; m=512},
    @{l=1000; m=800}
)
$methods = @('doubling', 'block', 'sylvester', 'adi', 'bdf2', 'ros2')

function Get-MatlabTreeMB([int]$rootPid) {
    $all = Get-CimInstance Win32_Process -Filter "Name='MATLAB.exe' OR Name='matlab.exe'" -ErrorAction SilentlyContinue
    if (-not $all) { return 0.0 }
    $byParent = @{}
    $byId = @{}
    foreach ($p in $all) {
        $byId[[int]$p.ProcessId] = $p
        $pp = [int]$p.ParentProcessId
        if (-not $byParent.ContainsKey($pp)) { $byParent[$pp] = @() }
        $byParent[$pp] += [int]$p.ProcessId
    }
    $queue = New-Object System.Collections.Generic.Queue[int]
    $seen = New-Object 'System.Collections.Generic.HashSet[int]'
    $queue.Enqueue($rootPid)
    [void]$seen.Add($rootPid)
    $total = 0.0
    while ($queue.Count -gt 0) {
        $cid = $queue.Dequeue()
        if ($byId.ContainsKey($cid)) {
            $total += [double]$byId[$cid].WorkingSetSize / 1MB
        }
        if ($byParent.ContainsKey($cid)) {
            foreach ($ch in $byParent[$cid]) {
                if ($seen.Add($ch)) { $queue.Enqueue($ch) }
            }
        }
    }
    return $total
}

$srcEsc = $srcDir.Replace("'", "''")
foreach ($cfg in $configs) {
    $l = $cfg.l
    $m = $cfg.m
    foreach ($meth in $methods) {
        $cmd = "addpath(genpath('$srcEsc')); r=(1:$l).'; c=(1:$m).'; E=[sin(r),cos(sqrt(2)*r)]/sqrt($l); F=[cos(c/2),sin(sqrt(3)*c)]/sqrt($m); p=struct('A',-gallery('lehmer',$l),'B',-gallery('minij',$m),'C',E*F.','X0',zeros($l,$m),'t',0:0.2:2,'seriesTolerance',1e-10); fprintf('MEM_READY\n'); pause(0.35); t0=tic; "
        switch ($meth) {
            'block'     { $cmd += "solveUnifiedCayleySMDE(p,'block',struct('useFastShift',true,'useExactRho',true,'tolMode','relative','earlyStop',true));" }
            'doubling'  { $cmd += "solveUnifiedCayleySMDE(p,'doubling',struct('useFastShift',true,'useExactRho',true,'tolMode','relative','earlyStop',true,'residualContinue',true));" }
            'sylvester' { $cmd += "solveSylvesterExpm(p);" }
            'adi'       { $cmd += "solveAdiExpm(p,struct('numShifts',8,'maxIter',120));" }
            'bdf2'      { $cmd += "solveMatrixBDF2(p,1);" }
            'ros2'      { $cmd += "solveMatrixROS2(p,1);" }
        }
        $cmd += " pause(0.15); fprintf('MEM_DONE %.4f\n', toc(t0)-0.15);"

        $logOut = [System.IO.Path]::GetTempFileName()
        $logErr = [System.IO.Path]::GetTempFileName()
        $proc = Start-Process -FilePath $matlab -ArgumentList "-batch `"$cmd`"" -PassThru -NoNewWindow -RedirectStandardOutput $logOut -RedirectStandardError $logErr
        $null = $proc.Handle

        $baseline = 0.0
        $peak = 0.0
        $readySeen = $false
        while (-not $proc.HasExited) {
            $ws = Get-MatlabTreeMB -rootPid $proc.Id
            if (-not $readySeen) {
                $txtNow = Get-Content $logOut -Raw -ErrorAction SilentlyContinue
                if ($txtNow -match 'MEM_READY') {
                    $readySeen = $true
                    $baseline = $ws
                    $peak = $ws
                }
            } else {
                if ($ws -gt $peak) { $peak = $ws }
            }
            Start-Sleep -Milliseconds 30
        }
        $proc.WaitForExit()
        $txt = Get-Content $logOut -Raw -ErrorAction SilentlyContinue
        $elapsed = 0
        if ($txt -match 'MEM_DONE\s+([0-9\.]+)') { $elapsed = [double]$matches[1] }
        $delta = [math]::Max(0.0, $peak - $baseline)
        $line = "$l,$m,$meth,$([math]::Round($baseline,2)),$([math]::Round($peak,2)),$([math]::Round($delta,2)),$elapsed,$($proc.ExitCode)"
        Add-Content $outCsv $line
        Write-Host $line
        Remove-Item $logOut, $logErr -ErrorAction SilentlyContinue
    }
}
Write-Host "Memory measurements saved to $outCsv"
