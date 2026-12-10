#!/bin/bash
# T56: every kind of `kt` against proofs, the separate checker and PFGW, on processor and card; all tests short
# (TESTS.md, section T56). Run from the repository root with Git Bash. PFGW is found through the environment
# variable KT_PFGW (not set: gmpy2 is used for the independent check, and the log says so). PY names Python 3.11
# with gmpy2 (default "py -3.11"). Lines that print a results path are cut to the file name.
set -u
K=generator/target/release/kt.exe
R=results/stage2/t56
L=logs/t56.log
PY=${PY:-py -3.11}
SCR=$(mktemp -d)
mkdir -p $R
clean() { sed -u -E 's#(record|results folder:) .*[/\\]#\1 #'; }
say() { echo "== $(date -u +%H:%M:%S) $*" | tee -a $L; }
hunt() { $K hunt record --results $R "$@" 2>&1 | grep -v -E '^\[[^]]*\] sieve [0-9]' | clean | tee -a $L; }

same() {  # $1 = odd K in the range; the four kinds on card and processor, then the records compared
  for kind in twin-sophie chain3 chain3-2 bitwin; do
    for dev in gpu cpu; do
      hunt --kind $kind --digits 5000 --device $dev --max-tests 4096 --depth 4294967296 --k-count $1 \
           --seed 56 --tag t56_same${2:-}_${kind}_$dev
    done
  done
  $PY - $R "${2:-}" <<'EOF' 2>&1 | tee -a $L
import json, sys
R, sfx = sys.argv[1], sys.argv[2]
keys = ("next_index", "tests_minus", "tests_plus", "minus_primes", "fermat_prp", "survivors", "depth", "gerbicz_failures")
for kind in ("twin-sophie", "chain3", "chain3-2", "bitwin"):
    a, b = (json.load(open(f"{R}/t56_same{sfx}_{kind}_{d}.json")) for d in ("gpu", "cpu"))
    ca, cb = ({k: r[k] for k in keys} | {"finds": len(r["twins"])} for r in (a, b))
    print(f"same{sfx} {kind}: {'EQUAL' if ca == cb else 'DIFFER'} card {ca} processor {cb}")
EOF
}

# Added after the first run (see TESTS.md, T56 result): the ranges of B2 held fewer survivors than 4,096, so B2
# is run again with a range of 2*10^8 odd K. `bash logs/t56.sh b2b` runs only this part.
if [ "${1:-}" = b2b ]; then
  say "B2b. card and processor again, range of 2*10^8 odd K"
  same 200000000 b
  rm -rf $SCR $R/sieve
  say "B2b done"
  exit 0
fi

say "T56 start; $($K --version); PFGW: $([ -n "${KT_PFGW:-}" ] && echo set || echo 'not set, gmpy2 instead')"
$K kinds | tee -a $L

say "A. processor hunts, one per kind"
hunt --kind riesel      --digits 5000 --device cpu --primes 8 --minutes 6 --seed 56 --tag t56_cpu_riesel
hunt --kind proth       --digits 5000 --device cpu --primes 8 --minutes 6 --seed 56 --tag t56_cpu_proth
hunt --kind twin        --digits 2000 --device cpu --finds 4  --minutes 6 --seed 56 --tag t56_cpu_twin
hunt --kind sophie      --digits 2000 --device cpu --finds 4  --minutes 6 --seed 56 --tag t56_cpu_sophie
hunt --kind cunningham2 --digits 2000 --device cpu --finds 4  --minutes 6 --seed 56 --tag t56_cpu_cunningham2
hunt --kind twin-sophie --digits 300  --device cpu --finds 4  --minutes 6 --seed 56 --tag t56_cpu_twin-sophie
hunt --kind chain3      --digits 300  --device cpu --finds 4  --minutes 6 --seed 56 --tag t56_cpu_chain3
hunt --kind chain3-2    --digits 300  --device cpu --finds 4  --minutes 6 --seed 56 --tag t56_cpu_chain3-2
hunt --kind bitwin      --digits 120  --device cpu --finds 3  --minutes 6 --seed 56 --tag t56_cpu_bitwin

say "B1. card hunts with finds expected in minutes"
hunt --kind riesel      --digits 5000 --device gpu --primes 4 --minutes 6  --seed 56 --tag t56_gpu_riesel
hunt --kind proth       --digits 5000 --device gpu --primes 4 --minutes 6  --seed 56 --tag t56_gpu_proth
hunt --kind twin        --digits 5000 --device gpu --finds 1  --minutes 10 --k-count 200000000 --seed 56 --tag t56_gpu_twin
hunt --kind sophie      --digits 5000 --device gpu --finds 1  --minutes 10 --k-count 200000000 --seed 56 --tag t56_gpu_sophie
hunt --kind cunningham2 --digits 5000 --device gpu --finds 1  --minutes 10 --k-count 200000000 --seed 56 --tag t56_gpu_cunningham2

say "B2. card and processor, same seed, depth and range, 4096 tests each (no find expected at 5000 digits)"
same 10000000

say "A+B. every find: proved status, separate checker, each member by PFGW"
$PY logs/t56_check.py $R/t56_cpu_*.json $R/t56_gpu_*.json $R/t56_same_*.json 2>&1 | tee -a $L

say "C. known primes proved again by kt"
cat > $SCR/known_minus.txt <<'EOF'
# Riesel 3*2^n-1, Mersenne 2^19937-1 (K = 1), and both members of four Sophie Germain pairs p, 2p+1
3 12676
3 18819
3 41628
1 19937
109433307 66452
109433307 66453
984798015 66444
984798015 66445
1213822389 81131
1213822389 81132
2540041185 114729
2540041185 114730
EOF
cat > $SCR/known_plus.txt <<'EOF'
# Proth 3*2^n+1
3 20909
3 34350
EOF
$K bench --file $SCR/known_minus.txt --side minus 2>&1 | tee -a $L
$K bench --file $SCR/known_plus.txt --side plus 2>&1 | tee -a $L
mkdir -p $R/certs
for km in "4648619711505 60000" "1693965 66443" "665551035 80025"; do
  set -- $km
  say "kt test --k $1 --m $2"
  $K test --k $1 --m $2 --cert $R/certs/t56_known_$1_$2.cert 2>&1 | clean | tee -a $L
  $PY software/recheck_cert.py $R/certs/t56_known_$1_$2.cert 2>&1 | clean | tee -a $L
done

say "D. large sizes, short: card self-test and 2,000 squarings against GMP"
$K selftest --device gpu 2>&1 | tee -a $L
for d in 100448 500000; do
  for s in minus plus; do
    say "bench gpu $d digits, side $s"
    $K bench --device gpu --digits $d --side $s 2>&1 | tee -a $L
  done
done

say "E. a riesel hunt in windows of 2,000 odd K that goes on to the next windows"
hunt --kind riesel --digits 300 --device cpu --k-count 2000 --next-window on --max-tests 500 --seed 56 --tag t56_windows
$PY logs/t56_windows.py $R/t56_windows.json 2>&1 | tee -a $L

rm -rf $SCR $R/sieve
say "T56 done"
