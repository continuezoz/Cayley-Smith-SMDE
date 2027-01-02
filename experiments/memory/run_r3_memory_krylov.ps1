# Cold-process process-tree peak working set measurement for Section 5.2 (Table 5.3).
# Measures term, block, doubling, EGA-exp, and EBA-exp at 160x128, 320x256, and 640x512 in MATLAB R2026b.
# Usage: powershell -ExecutionPolicy Bypass -File experiments\memory\run_r3_memory_krylov.ps1

$matlab = if ($env:MATLAB_EXE) { $env:MATLAB_EXE } else { 'matlab' }
$rootDir = Split-Path -Parent (Split-Path -Parent $PSScriptRoot)
$srcDir = Join-Path $rootDir 'src'
$resultsDir = Join-Path (Join-Path $rootDir 'data') 'results'
if (-not (Test-Path $resultsDir)) { New-Item -ItemType Directory -Path $resultsDir | Out-Null }
$outCsv = Join-Path $resultsDir 'r3_memory_krylov.csv'

"l,m,campaign,method,baseline_mib,peak_mib,delta_mib,elapsed_s,status,exit_code" | Set-Content $outCsv

$configs = @(
    @{l=160; m=128},
    @{l=320; m=256},
    @{l=640; m=512}
)
$methods = @('term', 'block', 'doubling', 'ega_exp', 'eba_exp')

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
foreach ($camp in @('primary', 'reproduction')) {
    $cfgList = if ($camp -eq 'primary') { $configs } else { $configs[($configs.Length-1)..0] }
    $mList = if ($camp -eq 'primary') { $methods } else { $methods[($methods.Length-1)..0] }
    foreach ($cfg in $cfgList) {
        $l = $cfg.l
        $m = $cfg.m
        foreach ($meth in $mList) {
            $cmd = "addpath(genpath('$srcEsc')); p=buildScalingCase('scaling_${l}x${m}_r2_T2'); p.seriesTolerance=1e-10; p.egaExpOptions=struct('maxSteps',30,'residualTolerance',1e-8,'maxWallTime',60); p.ebaExpOptions=struct('maxArnoldiSteps',70,'residualTolerance',1e-8,'quadratureRelTol',1e-10,'quadratureAbsTol',1e-12,'svdRelativeTolerance',1e-12,'materializeOutput',true); fprintf('MEM_READY\n'); pause(1.2); t0=tic; "
            switch ($meth) {
                'term'     { $cmd += "solveUnifiedCayleySMDE(p,'term',struct('useFastShift',true,'useExactRho',true,'tolMode','relative','earlyStop',true,'maxSeriesOrder',100000)); st='OK';" }
                'block'    { $cmd += "solveUnifiedCayleySMDE(p,'block',struct('useFastShift',true,'useExactRho',true,'tolMode','relative','earlyStop',true,'maxSeriesOrder',100000)); st='OK';" }
                'doubling' { $cmd += "solveUnifiedCayleySMDE(p,'doubling',struct('useFastShift',true,'useExactRho',true,'tolMode','relative','earlyStop',true,'residualContinue',true,'maxSeriesOrder',100000)); st='OK';" }
                'ega_exp'  { $cmd += "[~,mm]=solveEGAExpGlobal(p); st=char(mm.exitCategory);" }
                'eba_exp'  { $cmd += "[~,mm]=solveEBAExp(p); st=char(mm.exitCategory);" }
            }
            $cmd += " pause(0.4); fprintf('MEM_DONE %.4f %s\n', toc(t0)-0.4, st);"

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
            $status = 'ERR'
            if ($txt -match 'MEM_DONE\s+([0-9\.]+)\s+(\S+)') {
                $elapsed = [double]$matches[1]
                $status = $matches[2]
            }
            $delta = [math]::Max(0.0, $peak - $baseline)
            $line = "$l,$m,$camp,$meth,$([math]::Round($baseline,2)),$([math]::Round($peak,2)),$([math]::Round($delta,2)),$elapsed,$status,$($proc.ExitCode)"
            Add-Content $outCsv $line
            Write-Host $line
            Remove-Item $logOut, $logErr -ErrorAction SilentlyContinue
        }
    }
}
Write-Host "Krylov/unified memory measurements saved to $outCsv"
