#!/bin/bash
# T53, round 2b (after Task 2): lengths 2^17 and 2^18 with two outer passes, 200 squarings per timed
# run, each run checked against GMP; and 2^16 for comparison.
set -u
K=generator/target/release/kt.exe
run() { # digits outer local batch lwg jw
  echo "=== T53 r2b $1 [$2]+$3 batch $4 lwg $5 jw $6"
  $K bench --device gpu --digits $1 --outer $2 --local $3 --batch $4 --lwg $5 --jw $6 --squarings 200 2>&1 | grep -E "bench gpu|error|failed|panicked"
}
echo "== $(date -u +%H:%M:%S) T53 round 2b"
for o in 4,1 1,4 3,2 2,3; do for w in 128 256; do run 388342 $o 12 16 $w 64; done; done
for o in 3,1 1,3 4; do for w in 128 256; do run 388342 $o 13 16 $w 64; done; done
run 388342 4,1 12 16 256 128
run 388342 3,2 12 16 256 128
run 388342 3,2 12 16 256 32
for o in 3,3 4,2 2,4; do for w in 128 256; do run 500000 $o 12 8 $w 64; done; done
for o in 4,1 1,4 3,2; do for w in 128 256; do run 500000 $o 13 8 $w 64; done; done
run 500000 3,3 12 8 256 128
run 500000 3,3 12 8 256 32
run 500000 4,2 12 8 256 128
run 500000 3,3 12 16 256 64
run 500000 3,3 12 4 256 64
run 200700 2,2 12 32 256 64
run 200700 3,1 12 32 256 64
run 200700 4 12 32 256 64
echo "== $(date -u +%H:%M:%S) done"
