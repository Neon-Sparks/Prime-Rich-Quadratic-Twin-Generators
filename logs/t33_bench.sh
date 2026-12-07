#!/usr/bin/env bash
# T33: one-thread bench of `kt bench --reduce vfft` on the T27 candidate lists (see TESTS.md, T33). Run from the
# repo root:  bash logs/t33_bench.sh > logs/t33_bench.log
# 3 rounds per size and side; "wall" is the whole process (as T27 counts it), the bench line is kt's own sum.
# One fft round per size (−1 side) is run for a same-day baseline.
KT=generator/target/release/kt.exe
run() {  # digits side reduce
    local f=results/stage2/t27/cands_$1.txt
    local t0=$(date +%s.%N)
    local out=$("$KT" bench --file "$f" --side "$2" --reduce "$3" | tail -3 | tr '\n' ' ')
    local t1=$(date +%s.%N)
    echo "$1 $2 $3: wall $(awk "BEGIN{printf \"%.3f\", $t1-$t0}") s, wall/20 $(awk "BEGIN{printf \"%.4f\", ($t1-$t0)/20}") s | $out"
}
echo "T33 bench, kt build $(git rev-parse --short HEAD), $(date -u +%FT%TZ)"
for digits in 5000 10000 20000; do
    run $digits minus fft
    for round in 1 2 3; do
        run $digits minus vfft
        run $digits plus vfft
    done
done
