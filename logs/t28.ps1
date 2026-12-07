# T28: clock, power and thread count under load at 10,000 digits (see TESTS.md). Run from the repo root:
#   pwsh -File logs/t28.ps1
# Three 10-minute hunts (12 threads; 6 threads with one logical processor per core; 6 threads free), with Windows
# performance counters sampled about once a second into logs/t28_<setting>.csv. 60 s of idle sampling first and
# 60 s of rest between runs. A tag that already has a record is refused (delete the old record to repeat).
param([double]$Minutes = 10, [int]$Rest = 60)

$root = Split-Path $PSScriptRoot -Parent
$kt = Join-Path $root 'generator\target\release\kt.exe'
$counters = @(
    '\Processor Information(_Total)\% Processor Performance',
    '\Processor Information(_Total)\% Performance Limit',
    '\Processor Information(_Total)\Performance Limit Flags',
    '\Processor Information(_Total)\% Processor Utility',
    '\Energy Meter(RAPL_Package0_PKG)\Power',
    '\Thermal Zone Information(*)\High Precision Temperature'
)
$header = 'seconds,performance,limit,limit_flags,utility,package_watts,zone_kelvin_max'

# One line of samples; a failed reading gives an empty line (counted by the summary).
function Read-Line([System.Diagnostics.Stopwatch]$clock) {
    $s = Get-Counter -Counter $counters -ErrorAction SilentlyContinue
    $t = '{0:F2}' -f $clock.Elapsed.TotalSeconds
    if (-not $s) { return "$t,,,,,," }
    $v = @{}
    $zone = 0.0
    foreach ($c in $s.CounterSamples) {
        if ($c.Path -match 'thermal zone') { $zone = [math]::Max($zone, $c.CookedValue / 10.0) }
        elseif ($c.Path -match '% processor performance') { $v.perf = $c.CookedValue }
        elseif ($c.Path -match '% performance limit') { $v.limit = $c.CookedValue }
        elseif ($c.Path -match 'limit flags') { $v.flags = $c.CookedValue }
        elseif ($c.Path -match 'utility') { $v.util = $c.CookedValue }
        elseif ($c.Path -match 'power') { $v.watts = $c.CookedValue / 1000.0 }
    }
    return ('{0},{1:F1},{2:F0},{3:F0},{4:F1},{5:F2},{6:F1}' -f $t, $v.perf, $v.limit, $v.flags, $v.util, $v.watts, $zone)
}

function Sample-Idle([string]$name, [int]$seconds) {
    $csv = Join-Path $PSScriptRoot "t28_$name.csv"
    Set-Content $csv $header
    $clock = [System.Diagnostics.Stopwatch]::StartNew()
    while ($clock.Elapsed.TotalSeconds -lt $seconds) { Add-Content $csv (Read-Line $clock) }
}

function Run-Hunt([string]$name, [int]$threads, [long]$mask) {
    $tag = "t28_$name"
    if (Test-Path (Join-Path $root "results\stage2\$tag.json")) { throw "record $tag exists" }
    $csv = Join-Path $PSScriptRoot "t28_$name.csv"
    Set-Content $csv $header
    $log = Join-Path $PSScriptRoot "t28_$name.log"
    $hunt = "hunt record --digits 10000 --depth 2^30 --minutes $Minutes --seed 2 --reduce fft --threads $threads --tag $tag"
    "=== $name $(Get-Date -Format s): kt $hunt (affinity mask $('0x{0:X}' -f $mask))"
    $p = Start-Process -FilePath $kt -ArgumentList $hunt -PassThru -NoNewWindow -RedirectStandardOutput $log
    if ($mask -ne 0) { $p.ProcessorAffinity = [IntPtr]$mask }
    $clock = [System.Diagnostics.Stopwatch]::StartNew()
    while (-not $p.HasExited) { Add-Content $csv (Read-Line $clock) }
    $p.WaitForExit()
    "    exit code $($p.ExitCode) after $([int]$clock.Elapsed.TotalSeconds) s"
    Get-Content $log -Tail 3
}

"=== idle $(Get-Date -Format s)"
Sample-Idle 'idle' 60
Run-Hunt 't12' 12 0
Start-Sleep -Seconds $Rest
Run-Hunt 't6mask' 6 0x555      # logical processors 0, 2, 4, 6, 8, 10: one per core (core masks 0x3, 0xC, ...)
Start-Sleep -Seconds $Rest
Run-Hunt 't6free' 6 0
"=== done $(Get-Date -Format s)"
