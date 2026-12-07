#!/bin/bash
# T13 record-mode calibration (controller run, 6 Dec 2026)
KT=generator/target/release/kt.exe
for spec in "300 10" "1000 3" "2000 1" "3000 1"; do
  set -- $spec
  echo "=== cal_rec_$1 ($2 twins) $(date -u +%FT%TZ)"
  $KT hunt record --digits $1 --twins $2 --minutes 30 --seed 1 --tag cal_rec_$1
done
echo "=== cal_rec_1000_generic $(date -u +%FT%TZ)"
$KT hunt record --digits 1000 --twins 3 --minutes 30 --seed 1 --reduce generic --tag cal_rec_1000_generic
echo "=== done $(date -u +%FT%TZ)"
