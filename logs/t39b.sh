#!/bin/bash
# T39, the shortened rest (see TESTS.md, T39, "Change during the run"): the ladder goes on from its record with
# kt on one thread only above 100,448 digits, then the three proofs and re-checks as in logs/t39.sh.
#   bash logs/t39b.sh SCRATCH_FOLDER > logs/t39b.log 2>&1
KT=generator/target/release/kt.exe
CERTS=results/stage2/t39/certs
echo "=== ladder $(date -u +%FT%TZ)"
py -3.11 software/t39_ladder.py --work "$1" --resume --kt-whole-max 100448
echo "=== proofs of three known twins, three at once $(date -u +%FT%TZ)"
mkdir -p $CERTS
for spec in "15898321815 333645" "152748736824915 480480" "3756801695685 666669"; do
  set -- $spec
  ( t0=$(date +%s)
    cert=$CERTS/known_$1_$2.cert
    if out=$($KT test --k $1 --m $2 --reduce vfft --cert $cert 2>&1); then
      echo "--- $1 * 2^$2 -/+ 1, --reduce vfft: $(( $(date +%s) - t0 )) s"
    else
      echo "--- $1 * 2^$2 -/+ 1: FAILED with --reduce vfft after $(( $(date +%s) - t0 )) s:"; echo "$out"
      t0=$(date +%s)
      out=$($KT test --k $1 --m $2 --reduce special --cert $cert 2>&1)
      echo "--- $1 * 2^$2 -/+ 1, --reduce special (second try): $(( $(date +%s) - t0 )) s"
    fi
    echo "$out" ) &
done
wait
echo "=== certificates re-checked, three at once $(date -u +%FT%TZ)"
for f in $CERTS/known_*.cert; do
  ( t0=$(date +%s); out=$(py -3.11 software/recheck_cert.py $f 2>&1); echo "--- $f: $(( $(date +%s) - t0 )) s"; echo "$out" ) &
done
wait
echo "=== done $(date -u +%FT%TZ)"
