#!/usr/bin/env bash
# T31: one-thread bench of the checked Fermat test (`kt bench --side fermat --reduce vfft`) against the LLR test
# (`--side minus`) on the T27 candidate lists (see TESTS.md, T31). Run from the repo root:
#   bash logs/t31_bench.sh > logs/t31_bench.log
# 3 rounds per size and side; "wall" is the whole process (as T27 counts it), the bench lines are kt's own.
KT=generator/target/release/kt.exe
run() {  # digits side
    local f=results/stage2/t27/cands_$1.txt
    local t0=$(date +%s.%N)
    local out=$("$KT" bench --file "$f" --side "$2" --reduce vfft | tail -4 | tr '\n' ' ')
    local t1=$(date +%s.%N)
    echo "$1 $2 vfft: wall $(awk "BEGIN{printf \"%.3f\", $t1-$t0}") s, wall/20 $(awk "BEGIN{printf \"%.4f\", ($t1-$t0)/20}") s | $out"
}
echo "T31 bench, kt build $(git rev-parse --short HEAD), $(date -u +%FT%TZ)"
for digits in 5000 10000; do
    for round in 1 2 3; do
        run $digits minus
        run $digits fermat
    done
done
