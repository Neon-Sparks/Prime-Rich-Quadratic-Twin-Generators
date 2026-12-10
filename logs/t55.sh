#!/bin/bash
# T55: three primes on the card, screening by kt bench. Run from the repository root, nothing else running.
set -u
K=generator/target/release/kt.exe; L=logs/t55.log
run() { echo "== $*" | tee -a $L; $K bench --device gpu "$@" 2>&1 | tail -n 3 | tee -a $L; }
screen() { # digits, batches, then outer/local pairs
  local n=$1 bs=$2; shift 2
  run --digits $n
  for ol in "$@"; do for w in 128 256; do for b in $bs; do
    run --digits $n --primes 3 --outer ${ol%+*} --local ${ol#*+} --lwg $w --batch $b
  done; done; done
}
echo "== $(date -u +%H:%M:%S) T55 screening" | tee -a $L
screen 60000  "64 128 256" 1+13 2+12 3+11
screen 125000 "32 64 128"  2+13 3+12 4+11
screen 250000 "16 32 64"   3+13 4+12 5+11
screen 500000 "8 16 32"    4+13 5+12 3,2+12 2,2+13
for ol in 4,2+12 3,3+12 3,2+13 5+13; do for w in 128 256; do for b in 4 8 16; do
  run --digits 1000000 --primes 3 --outer ${ol%+*} --local ${ol#*+} --lwg $w --batch $b
done; done; done
run --digits 100448; run --digits 100448 --primes 3
run --digits 388342; run --digits 388342 --primes 3
echo "== $(date -u +%H:%M:%S) done" | tee -a $L
