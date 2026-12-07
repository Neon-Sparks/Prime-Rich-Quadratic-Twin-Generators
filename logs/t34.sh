#!/bin/bash
# T34: re-calibration with the own transform and the checked order (see TESTS.md, T34). Run from the repo root
# on an otherwise idle PC:  bash logs/t34.sh > logs/t34.log 2>&1
KT=generator/target/release/kt.exe
for spec in "1000 30" "2000 30" "3000 30" "5000 150"; do
  set -- $spec
  echo "=== t34_$1 (3 twins, cap $2 min) $(date -u +%FT%TZ)"
  $KT hunt record --digits $1 --exact-digits --twins 3 --minutes $2 --seed 7 --tag t34_$1
done
for t in 6 12; do
  echo "=== t34_thr$t $(date -u +%FT%TZ)"
  $KT hunt record --digits 3000 --depth 2^26 --threads $t --max-tests $((250*t)) --seed 7 --tag t34_thr$t
done
echo "=== done $(date -u +%FT%TZ)"
