#!/bin/bash
# T47: the rule that picks lanes and test threads from a load trial, against the settings forced by hand (see
# TESTS.md, T47). Run from the repo root on an otherwise idle PC:  bash logs/t47.sh > logs/t47.log 2>&1
KT=generator/target/release/kt.exe
RES=results/stage2
# An existing tag would be resumed and stop at once (its test cap is reached): refuse to run over old records.
if ls $RES/t47_*.json >/dev/null 2>&1; then echo "records of an earlier T47 run exist in $RES: move them away first"; exit 1; fi

# one hunt: digits, test cap, setting, round
hunt() {
  local tag=t47_$1_$3_$4
  echo "=== $tag $(date -u +%FT%TZ)"
  unset KT_SIMD
  local opts=""
  case $3 in
    8x12) export KT_SIMD=avx512; opts="--threads 12" ;;
    4x12) export KT_SIMD=avx2; opts="--threads 12" ;;
    8x6) export KT_SIMD=avx512; opts="--threads 6" ;;
    4x6) export KT_SIMD=avx2; opts="--threads 6" ;;
    fft) opts="--threads 12 --reduce fft" ;;
    rule) opts="--load-trial on" ;;
    *) echo "unknown setting $3"; exit 1 ;;
  esac
  $KT hunt record --digits $1 --exact-digits --k-count 2e7 --depth 2^26 --max-tests $2 --seed 7 --results $RES --tag $tag $opts
  unset KT_SIMD
}

for spec in "5000 15360" "10000 3456"; do
  set -- $spec
  hunt $1 $2 8x12 r1
  hunt $1 $2 rule r1
  hunt $1 $2 rule r2
  hunt $1 $2 8x12 r2
done
for s in 8x12 4x12 8x6 4x6 fft rule; do hunt 20000 576 $s r1; done
for s in rule fft 4x6 8x6 4x12 8x12; do hunt 20000 576 $s r2; done
for s in 8x12 4x12 8x6 4x6 fft rule; do hunt 50000 96 $s r1; done
for s in 4x12 8x6 4x6 fft rule; do hunt 100448 48 $s r1; done
echo "=== done $(date -u +%FT%TZ)"
