#!/bin/bash
# T20: whole-PC throughput, AVX2 against AVX-512 passes (controller run, 7 Dec 2026). Run from the repo root.
KT=generator/target/release/kt.exe
perf() {  # sample the processor performance counter once a second until $1 exits
  powershell.exe -NoProfile -Command "\$s=@(); while (Get-Process -Id $1 -ErrorAction SilentlyContinue) { \$s += (Get-Counter '\Processor Information(_Total)\% Processor Performance' -SampleInterval 1 -MaxSamples 1).CounterSamples[0].CookedValue }; if (\$s.Count) { 'perf counter: n={0} mean={1:N1} min={2:N1} max={3:N1}' -f \$s.Count, (\$s | Measure-Object -Average).Average, (\$s | Measure-Object -Minimum).Minimum, (\$s | Measure-Object -Maximum).Maximum }"
}
hunt() {  # level size round
  local L=$1 S=$2 r=$3
  if [ $S = 3k ]; then args="--digits 3000 --depth 2^26 --max-tests 3000"; else args="--digits 10000 --depth 2^30 --max-tests 240"; fi
  echo "=== hunt $L $S round $r $(date -u +%FT%TZ)"
  KT_SIMD=$L $KT hunt record $args --threads 12 --seed 2 --reduce fft --tag c2_simd_${L}_${S}_$r &
  local pid=$!
  local wpid=$(cat /proc/$pid/winpid 2>/dev/null)
  sleep 2; wpid=$(ps -W | awk -v p=$pid '$1==p{print $4}')
  [ -n "$wpid" ] && perf $wpid
  wait $pid
}
for r in 1 2; do
  if [ $r = 1 ]; then order="avx512 avx2 scalar"; else order="scalar avx2 avx512"; fi
  for L in $order; do
    hunt $L 3k $r
    hunt $L 10k $r
    for d in 3000 10000; do
      echo "== time $L $d round $r $(date -u +%FT%TZ)"
      KT_SIMD=$L $KT time --digits $d --reduce fft
    done
  done
done
echo "=== done $(date -u +%FT%TZ)"
