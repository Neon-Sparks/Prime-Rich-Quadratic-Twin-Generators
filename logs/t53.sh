#!/bin/bash
# T53, round 1: the stage splits with one outer pass at lengths 2^16, 2^17 and 2^18, each with work
# groups of 128 and 256 and the joined kernels' columns at 32, 64 and 128. 200 squarings per timed
# run, each run checked against GMP. Run from the repository root, nothing else running.
set -u
K=generator/target/release/kt.exe
run() { # digits outer local batch
  for lwg in 128 256; do
    for jw in 32 64 128; do
      echo "=== T53 r1 $1 [$2]+$3 batch $4 lwg $lwg jw $jw"
      $K bench --device gpu --digits $1 --outer $2 --local $3 --batch $4 --lwg $lwg --jw $jw --squarings 200 2>&1 | grep -E "bench gpu|error|Error|failed|panicked|graphics card"
    done
  done
}
echo "== $(date -u +%H:%M:%S) T53 round 1"
run 200700 4 12 32
run 200700 3 13 32
run 388342 5 12 16
run 388342 4 13 16
run 500000 6 12 8
run 500000 5 13 8
echo "== $(date -u +%H:%M:%S) done"
