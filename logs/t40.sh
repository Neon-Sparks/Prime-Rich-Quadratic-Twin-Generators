#!/bin/bash
# T40: 8 lanes (default) against 4 lanes (KT_SIMD=avx2) for the own transform in whole-PC hunts (see TESTS.md,
# T40). Run from the repo root on an otherwise idle PC:  bash logs/t40.sh > logs/t40.log 2>&1
KT=generator/target/release/kt.exe
# An existing tag would be resumed and stop at once (its test cap is reached): refuse to run over old records.
if ls results/stage2/t40_*.json >/dev/null 2>&1; then echo "records of an earlier T40 run exist in results/stage2: move them away first"; exit 1; fi
for spec in "5000 15360" "10000 3456" "20000 576"; do
  set -- $spec
  for run in "8 r1" "4 r1" "4 r2" "8 r2"; do
    set -- $1 $2 $run
    echo "=== t40_$1_$3_$4 $(date -u +%FT%TZ)"
    if [ $3 = 4 ]; then export KT_SIMD=avx2; else unset KT_SIMD; fi
    $KT hunt record --digits $1 --exact-digits --k-count 2e7 --depth 2^26 --max-tests $2 --seed 7 --tag t40_$1_$3_$4
  done
done
unset KT_SIMD
echo "=== done $(date -u +%FT%TZ)"
