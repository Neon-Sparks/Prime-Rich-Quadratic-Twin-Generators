#!/bin/bash
# T53, round 2: the best two settings of round 1 per length with batches of half and double.
set -u
K=generator/target/release/kt.exe
run() { # digits outer local lwg jw batches...
  d=$1; o=$2; l=$3; w=$4; j=$5; shift 5
  for b in "$@"; do
    echo "=== T53 r2 $d [$o]+$l batch $b lwg $w jw $j"
    $K bench --device gpu --digits $d --outer $o --local $l --batch $b --lwg $w --jw $j --squarings 200 2>&1 | grep -E "bench gpu|error|failed|panicked"
  done
}
echo "== $(date -u +%H:%M:%S) T53 round 2"
run 200700 4 12 256 64 16 32 64
run 200700 4 12 128 64 16 32 64
run 388342 4 13 128 128 8 16 32
run 388342 4 13 256 64 8 16 32
run 500000 5 13 128 64 4 8 16
run 500000 5 13 256 32 4 8 16
echo "== $(date -u +%H:%M:%S) done"
