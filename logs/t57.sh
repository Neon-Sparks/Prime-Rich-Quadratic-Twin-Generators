#!/bin/bash
# T57: the eleven kinds added since T56 against known primes, both certificate checkers, PFGW and a count over every
# candidate (TESTS.md, section T57). Processor only, all short. Run from the repository root with Git Bash. PFGW is
# found through the environment variable KT_PFGW (never written here). PY names Python 3.11 with gmpy2 (default
# "py -3.11"). Lines that print a results path are cut to the file name.
set -u
K=generator/target/release/kt.exe
R=results/stage2/t57
L=logs/t57.log
PY=${PY:-py -3.11}
C="$PY logs/t57_check.py"
mkdir -p $R
clean() { sed -u -E 's#(record|results folder:) .*[/\\]#\1 #; s#[A-Za-z]:[/\\][^ ;,)]*#<path>#g'; }
say() { echo "== $(date -u +%H:%M:%S) $*" | tee -a $L; }
hunt() { $K hunt record --results $R --seed 57 --finds none --minutes 8 "$@" 2>&1 \
         | grep -v -E '^\[[^]]*\] sieve [0-9]' | clean | tee -a $L; }
check() { "$@" 2>&1 | clean | tee -a $L; }

# Added after the first run (see TESTS.md, T57 result): `bash logs/t57.sh resume` (1) checks the finds of the base
# kinds again with PFGW given the primes of b, b - 1 and b + 1 as helper factors (PFGW's own factoring fell short
# of the factored third for 6 finds in the first pass), and (2) runs part C, D (`kt prove`) again whole: the
# computer shut down in the middle of it.
if [ "${1:-}" = resume ]; then
  say "resume after the shutdown; $($K --version); PFGW: $([ -n "${KT_PFGW:-}" ] && echo 'set (KT_PFGW)' || echo 'not set')"
  say "A, B. finds of the base kinds again, PFGW with helper primes of b, b-1, b+1"
  check $C finds $R/t57_gfermat.json $R/t57_cyclo-plus.json $R/t57_cyclo-minus.json $R/t57_cyclo.json \
    $(ls $R/t57_same_*.json | grep -v status)
  say "C, D. kt prove again, whole: known primes, composites, rule-line probable primes, parameters outside the rules"
  rm -f $R/certs/t57_prove_*.cert $R/certs/t57_np_*.cert
  check $C prove $R
  rm -rf $R/sieve
  find $R -name '*.sieve' -delete
  say "T57 resume done"
  exit 0
fi

say "T57 start;$($K --version); PFGW: $([ -n "${KT_PFGW:-}" ] && echo 'set (KT_PFGW)' || echo 'not set')"
$K kinds | tee -a $L

say "A. one hunt per kind, every survivor of a given range"
hunt --kind gfermat     --n 8 --b-lo 64700000 --b-hi 64704000 --tag t57_gfermat
hunt --kind cyclo-plus  --n 8 --b-lo 720000 --b-hi 722000 --tag t57_cyclo-plus
hunt --kind cyclo-minus --n 8 --b-lo 720000 --b-hi 724000 --tag t57_cyclo-minus
hunt --kind cyclo       --n 6 --b-lo 20000 --b-hi 120000 --tag t57_cyclo
hunt --kind roof        --m 2490 --k-lo 2379852357570600000 --k-hi 2379852357570618000 --tag t57_roof
hunt --kind gm-norm     --p-lo 3 --p-hi 15000 --tag t57_gm-norm
hunt --kind em-norm     --p-lo 5 --p-hi 11000 --tag t57_em-norm
hunt --kind gspiral        --l 64 --b 63780439 --a-lo 6330001 --a-hi 6336001 --tag t57_gspiral
hunt --kind gspiral-mirror --l 64 --b 63780439 --a-lo 6330001 --a-hi 6336001 --tag t57_gspiral-mirror
hunt --kind gmult --j 1    --l 64 --b 63435988 --a-lo 7340000 --a-hi 7343000 --tag t57_gmult
hunt --kind espiral        --l 96 --b 184330   --a-lo 110000 --a-hi 113000 --tag t57_espiral

say "Cov. spiral rows through a rule-line probable prime"
hunt --kind gspiral        --l 32 --b 35023 --a-lo 34423 --a-hi 35623 --tag t57_cov_gspiral
hunt --kind gspiral-mirror --l 32 --b 35023 --a-lo 34423 --a-hi 35623 --tag t57_cov_gspiral-mirror
hunt --kind gmult --j 4    --l 32 --b 35173 --a-lo 34573 --a-hi 35773 --tag t57_cov_gmult4
hunt --kind gmult --j 1    --l 32 --b 35705 --a-lo 35105 --a-hi 36305 --tag t57_cov_gmult1
hunt --kind espiral        --l 48 --b 1432  --a-lo 1132 --a-hi 1732 --tag t57_cov_espiral

say "B. the fast checked chain against GMP: the same hunt with --reduce vfft and --reduce generic"
for red in vfft generic; do
  hunt --kind gfermat    --n 8  --b-lo 700000 --b-hi 704000 --reduce $red --tag t57_same_gfermat8_$red
  hunt --kind gfermat    --n 10 --b-lo 1000 --b-hi 3000     --reduce $red --tag t57_same_gfermat10_$red
  hunt --kind cyclo-plus --n 8  --b-lo 700000 --b-hi 702000 --reduce $red --tag t57_same_cyclo-plus8_$red
  hunt --kind cyclo-plus --n 10 --b-lo 1000 --b-hi 2000     --reduce $red --tag t57_same_cyclo-plus10_$red
done
$K hunts --results $R | clean | tee -a $L

say "A, Cov, B. every find: status, kt recheck, recheck_cert.py, PFGW, gmpy2"
check $C finds $(ls $R/t57_*.json | grep -v -E "status|gmpy2")

say "A, Cov. completeness: gmpy2 over every candidate of each range, and the coverage rule"
check $C complete $R/t57_gfermat.json     gfermat     n=8 lo=64700000 hi=64704000
check $C complete $R/t57_cyclo-plus.json  cyclo-plus  n=8 lo=720000 hi=722000
check $C complete $R/t57_cyclo-minus.json cyclo-minus n=8 lo=720000 hi=724000
check $C complete $R/t57_cyclo.json       cyclo       n=6 lo=20000 hi=120000
check $C complete $R/t57_roof.json        roof        m=2490 lo=2379852357570600000 hi=2379852357570618000
check $C complete $R/t57_gm-norm.json     gm-norm     lo=3 hi=15000
check $C complete $R/t57_em-norm.json     em-norm     lo=5 hi=11000
check $C complete $R/t57_gspiral.json        gspiral        L=64 b=63780439 lo=6330001 hi=6336001
check $C complete $R/t57_gspiral-mirror.json gspiral-mirror L=64 b=63780439 lo=6330001 hi=6336001
check $C complete $R/t57_gmult.json          gmult    j=1   L=64 b=63435988 lo=7340000 hi=7343000
check $C complete $R/t57_espiral.json        espiral        L=96 b=184330 lo=110000 hi=113000
check $C complete $R/t57_cov_gspiral.json        gspiral        L=32 b=35023 lo=34423 hi=35623
check $C complete $R/t57_cov_gspiral-mirror.json gspiral-mirror L=32 b=35023 lo=34423 hi=35623
check $C complete $R/t57_cov_gmult4.json         gmult    j=4   L=32 b=35173 lo=34573 hi=35773
check $C complete $R/t57_cov_gmult1.json         gmult    j=1   L=32 b=35705 lo=35105 hi=36305
check $C complete $R/t57_cov_espiral.json        espiral        L=48 b=1432 lo=1132 hi=1732

say "B. vfft against generic, record by record"
for t in gfermat8 gfermat10 cyclo-plus8 cyclo-plus10; do
  check $C same $R/t57_same_${t}_vfft.json $R/t57_same_${t}_generic.json
done

say "C. the recalled generalised Fermat table checked by gmpy2"
check $C known

say "C, D. kt prove: known primes, composites, rule-line probable primes, parameters outside the rules"
check $C prove $R

rm -rf $R/sieve
find $R -name '*.sieve' -delete
say "T57 done"
