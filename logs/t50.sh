#!/bin/bash
# T50: whole checked tests on the card, verdicts against the processor's (TESTS.md, section T50).
# Run from the repository root. Card runs one after another, nothing else running; the processor's
# runs come after all card runs, while the card is idle.
set -u
S=generator/kt-gpu-spike/target/release/kt-gpu-spike.exe
R=results/stage2
RES=generator/kt-gpu-spike/target/t50res
L=logs/t50.log
say() { echo "== $(date -u +%H:%M:%S) $*" | tee -a $L; }

TWO_10k="--plan :12 --local 12 --lwg 256 --b 1024 --lws 64"
TWO_50k="--plan 4:10 --local 10 --lwg 64 --b 128 --lws 64"
TWO_100k="--plan 4:11 --local 11 --lwg 128 --b 64 --lws 64"
THREE="--primes 3 --lws 64"

phase=${1:-all}

if [ "$phase" = cards ] || [ "$phase" = all ]; then
  for size in 10k 50k 100k; do
    case $size in 10k) n=1365; two=$TWO_10k;; 50k) n=341; two=$TWO_50k;; 100k) n=85; two=$TWO_100k;; esac
    say "card, two primes, $size"
    $S chain $size $two --cands $R/t50_cands_$size.txt --count $n --keep 4 --res $RES --power 1 \
      --out $R/t50_card_two_$size.json 2>&1 | tee -a $L
    say "card, three primes, $size"
    $S chain $size $THREE --cands $R/t50_cands_$size.txt --count $n --keep 4 --res $RES --power 1 \
      --out $R/t50_card_three_$size.json 2>&1 | tee -a $L
  done
  say "card, three primes, 100k, 5 more batches"
  $S chain 100k $THREE --cands $R/t50_cands_100k.txt --skip 85 --count 425 --power 1 \
    --out $R/t50_card_three_100k_extra.json 2>&1 | tee -a $L
fi

if [ "$phase" = cpu ] || [ "$phase" = all ]; then
  for size in 10k 50k 100k; do
    case $size in 10k) n=1365;; 50k) n=341;; 100k) n=85;; esac
    say "processor, fermat_batch, $size"
    $S cpu $size --cands $R/t50_cands_$size.txt --count $n --out $R/t50_cpu_$size.json 2>&1 | tee -a $L
  done
  for size in 10k 50k 100k; do
    say "whole residues against GMP, $size"
    $S gmpres $size --res $RES/two_$size.txt,$RES/three_$size.txt --out $R/t50_gmpres_$size.json 2>&1 | tee -a $L
  done
fi
