#!/bin/bash
# T51: fewer trips through the card's memory per squaring. Run from the repository root.
# For each size and configuration: the check mode (1,000 squarings and one product
# against GMP), then the timing (200 warm-up squarings, 3 rounds of 2,000, median; the
# card's residues after all 6,200 squarings compared with GMP). One run at a time.
set -u
S=generator/kt-gpu-spike/target/release/kt-gpu-spike.exe
B10="--plan :12 --local 12 --lwg 256 --b 1024 --lws 64"
B50="--plan 4:10 --local 10 --lwg 64 --b 128 --lws 64"
B100="--plan 4:11 --local 11 --lwg 128 --b 64 --lws 64"
# Settings of the joined kernels, from short screening runs (columns per group, digits
# per fold item, threads per group, coefficients per rebuild item).
J_B1="--jw 64 --jlwg 132 --jtj 4"
J_B2="--jw 64 --jlb 8 --jlwg 128"
J_B12="--jw 64 --jlb 8 --jlwg 132 --jtj 4"
for size in 10k 50k 100k; do
  case $size in
    10k) B=$B10 ;;
    50k) B=$B50 ;;
    100k) B=$B100 ;;
  esac
  for cfg in base split b1 b2 b1b2 base_again; do
    case $cfg in
      base|base_again) X="" ;;
      split) X="--split-sq" ;;
      b1) X="--join-rebuild $J_B1" ;;
      b2) X="--join-fold $J_B2" ;;
      b1b2) X="--join-rebuild --join-fold $J_B12" ;;
    esac
    echo "=== T51 $size $cfg: $B $X"
    $S check $size $B $X --steps 1000 2>&1 | grep -E "check|joined|FAIL|panicked"
    $S time $size $B $X --steps 2000 --rounds 3 --power-secs 0 2>&1 | grep -E "^time|FAIL|panicked"
  done
done
echo "=== T51 done"
