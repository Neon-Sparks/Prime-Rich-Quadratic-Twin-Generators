#!/bin/bash
# T53, round 3: the best setting per length (and the runner-up at 2^18), 2,000 squarings per timed
# run, three times each, every run checked against GMP.
set -u
K=generator/target/release/kt.exe
run() { # digits outer local batch lwg jw
  for i in 1 2 3; do
    echo "=== T53 r3 $1 [$2]+$3 batch $4 lwg $5 jw $6 run $i"
    $K bench --device gpu --digits $1 --outer $2 --local $3 --batch $4 --lwg $5 --jw $6 --squarings 2000 2>&1 | grep -E "bench gpu|error|failed|panicked"
  done
}
echo "== $(date -u +%H:%M:%S) T53 round 3"
run 200700 4 12 32 256 64
run 388342 4 13 16 128 64
run 500000 4,2 12 8 128 64
run 500000 3,3 12 8 128 64
echo "== $(date -u +%H:%M:%S) done"
