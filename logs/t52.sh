#!/bin/bash
# T52: hunts on the card with the product program (TESTS.md, section T52). Run from the repository root.
set -u
K=generator/target/release/kt.exe
L=logs/t52.log
say() { echo "== $(date -u +%H:%M:%S) $*" | tee -a $L; }
say "run 1: 10,000 digits to the first twin"
$K hunt record --digits 10000 --device gpu --twins 1 --seed 52 --tag t52_10k 2>&1 | tee -a $L
say "run 2: 50,000 digits, 8 minutes"
$K hunt record --digits 50000 --device gpu --minutes 8 --seed 52 --tag t52_50k 2>&1 | tee -a $L
say "run 3: 100,448 digits, 10 minutes"
$K hunt record --digits 100448 --device gpu --minutes 10 --seed 52 --tag t52_100k 2>&1 | tee -a $L
say "done"
