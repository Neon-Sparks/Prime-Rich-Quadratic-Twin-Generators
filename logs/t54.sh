#!/bin/bash
# T54: three hunts on the card at record sizes, one after another. Run from the repository root,
# nothing else running.
set -u
K=generator/target/release/kt.exe; L=logs/t54.log
echo "== $(date -u +%H:%M:%S) run 1: 200,700 digits, 20 minutes" | tee -a $L
$K hunt record --digits 200700 --device gpu --minutes 20 --seed 54 --tag t54_200k 2>&1 | tee -a $L
echo "== $(date -u +%H:%M:%S) run 2: 388,342 digits, 30 minutes" | tee -a $L
$K hunt record --digits 388342 --device gpu --minutes 30 --seed 54 --tag t54_388k 2>&1 | tee -a $L
echo "== $(date -u +%H:%M:%S) run 3: 500,000 digits, 40 minutes" | tee -a $L
$K hunt record --digits 500000 --device gpu --minutes 40 --seed 54 --tag t54_500k 2>&1 | tee -a $L
echo "== $(date -u +%H:%M:%S) done" | tee -a $L
