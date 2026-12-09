#!/bin/bash
# T48: the rule's run against the forced run of the setting it takes, at 100,448 digits, three times each (see
# TESTS.md, T48). Run from the repo root on an otherwise idle PC:  bash logs/t48.sh > logs/t48.log 2>&1
KT=generator/target/release/kt.exe
RES=results/stage2
# An existing tag would be resumed and stop at once (its test cap is reached): refuse to run over old records.
if ls $RES/t48_*.json >/dev/null 2>&1; then echo "records of an earlier T48 run exist in $RES: move them away first"; exit 1; fi

# one hunt: setting, round
hunt() {
  local tag=t48_100448_$1_$2
  echo "=== $tag $(date -u +%FT%TZ)"
  unset KT_SIMD
  local opts=""
  case $1 in
    4x6) export KT_SIMD=avx2; opts="--threads 6" ;;
    rule) opts="--load-trial on" ;;
    *) echo "unknown setting $1"; exit 1 ;;
  esac
  $KT hunt record --digits 100448 --exact-digits --k-count 2e7 --depth 2^26 --max-tests 48 --seed 7 --results $RES --tag $tag $opts
  unset KT_SIMD
}

hunt 4x6 r1
hunt rule r1
hunt rule r2
hunt 4x6 r2
hunt 4x6 r3
hunt rule r3
echo "=== done $(date -u +%FT%TZ)"
