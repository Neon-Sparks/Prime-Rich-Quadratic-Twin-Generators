# T31: 12-thread vfft hunts with the checked order (--chain checked) and with the plain order (spot checks), with
# the T28 power counters (see TESTS.md, T31).
# Run from the repo root:
#   pwsh -File logs/t31.ps1
# 10-minute hunts at 10,000 digits, checked then plain, and 5-minute hunts at 5,000 digits, checked then plain,
# each as T28's t12 setting. Windows performance counters are sampled about once a second into
# logs/t31_<name>.csv. 60 s of idle sampling first and 60 s of rest between runs. A tag that already has a record
# is refused (delete the old record to repeat).
param([int]$Rest = 60)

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
    $csv = Join-Path $PSScriptRoot "t31_$name.csv"
    Set-Content $csv $header
    $clock = [System.Diagnostics.Stopwatch]::StartNew()
    while ($clock.Elapsed.TotalSeconds -lt $seconds) { Add-Content $csv (Read-Line $clock) }
}

function Run-Hunt([string]$name, [int]$digits, [double]$minutes, [string]$chain) {
    $tag = "t31_$name"
    if (Test-Path (Join-Path $root "results\stage2\$tag.json")) { throw "record $tag exists" }
    $csv = Join-Path $PSScriptRoot "t31_$name.csv"
    Set-Content $csv $header
    $log = Join-Path $PSScriptRoot "t31_$name.log"
    $hunt = "hunt record --digits $digits --depth 2^30 --minutes $minutes --seed 2 --reduce vfft --chain $chain --threads 12 --tag $tag"
    "=== $name $(Get-Date -Format s): kt $hunt"
    $p = Start-Process -FilePath $kt -ArgumentList $hunt -PassThru -NoNewWindow -RedirectStandardOutput $log
    $clock = [System.Diagnostics.Stopwatch]::StartNew()
    while (-not $p.HasExited) { Add-Content $csv (Read-Line $clock) }
    $p.WaitForExit()
    "    exit code $($p.ExitCode) after $([int]$clock.Elapsed.TotalSeconds) s"
    Get-Content $log -Tail 3
}

"=== idle $(Get-Date -Format s)"
Sample-Idle 'idle' 60
Run-Hunt '10000' 10000 10 'checked'
Start-Sleep -Seconds $Rest
Run-Hunt '10000_plain' 10000 10 'plain'
Start-Sleep -Seconds $Rest
Run-Hunt '5000' 5000 5 'checked'
Start-Sleep -Seconds $Rest
Run-Hunt '5000_plain' 5000 5 'plain'
"=== done $(Get-Date -Format s)"
