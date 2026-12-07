#!/bin/bash
# T18 re-calibration with fast squaring (controller run, 7 Dec 2026)
KT=generator/target/release/kt.exe
for spec in "1000 3" "2000 2" "3000 2"; do
  set -- $spec
  echo "=== c2_rec_$1 ($2 twins) $(date -u +%FT%TZ)"
  $KT hunt record --digits $1 --twins $2 --minutes 30 --seed 2 --reduce auto --tag c2_rec_$1
done
for t in 6 12; do
  echo "=== c2_thr$t $(date -u +%FT%TZ)"
  $KT hunt record --digits 3000 --depth 2^26 --threads $t --max-tests $((250*t)) --seed 2 --reduce auto --tag c2_thr$t
done
for d in 5000 10000; do
  for r in special fft; do
    echo "== $d $r $(date -u +%FT%TZ)"
    $KT time --digits $d --reduce $r
  done
done
echo "=== done $(date -u +%FT%TZ)"
