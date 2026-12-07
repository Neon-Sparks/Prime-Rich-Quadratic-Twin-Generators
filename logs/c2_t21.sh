#!/bin/bash
# T21: AVX2 against AVX-512 on 12 threads at 5,000 / 10,000 / 20,000 digits (controller run). Run from the repo root.
KT=generator/target/release/kt.exe
run() {  # level digits depth max round
  echo "=== $1 $2 round $5 $(date -u +%FT%TZ)"
  KT_SIMD=$1 $KT hunt record --digits $2 --depth $3 --max-tests $4 --threads 12 --seed 2 --reduce fft --tag c2_lvl_$1_$2_$5
}
for r in 1 2; do
  if [ $r = 1 ]; then order="avx512 avx2"; else order="avx2 avx512"; fi
  for L in $order; do
    run $L 5000 2^28 1200 $r
    run $L 10000 2^30 1200 $r
    run $L 20000 2^30 300 $r
  done
done
echo "=== done $(date -u +%FT%TZ)"
