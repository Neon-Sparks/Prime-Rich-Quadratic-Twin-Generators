#!/bin/bash
# T39: size ladder against PFGW, then the four known twins proved again by kt (see TESTS.md, T39). Run from the
# repo root on an otherwise idle PC, with KT_PFGW set to the PFGW program file and a scratch folder as argument:
#   bash logs/t39.sh SCRATCH_FOLDER > logs/t39.log 2>&1
KT=generator/target/release/kt.exe
CERTS=results/stage2/t39/certs
echo "=== ladder $(date -u +%FT%TZ)"
py -3.11 software/t39_ladder.py --work "$1"
echo "=== proofs of the known twins, four at once $(date -u +%FT%TZ)"
mkdir -p $CERTS
for spec in "15898321815 333645 vfft" "152748736824915 480480 vfft" "3756801695685 666669 vfft" "2996863034895 1290000 fft"; do
  set -- $spec
  ( t0=$(date +%s)
    out=$($KT test --k $1 --m $2 --reduce $3 --cert $CERTS/known_$1_$2.cert 2>&1)
    echo "--- $1 * 2^$2 -/+ 1, --reduce $3: $(( $(date +%s) - t0 )) s"; echo "$out" ) &
done
wait
echo "=== certificates re-checked, four at once $(date -u +%FT%TZ)"
for f in $CERTS/known_*.cert; do
  ( t0=$(date +%s); out=$(py -3.11 software/recheck_cert.py $f 2>&1); echo "--- $f: $(( $(date +%s) - t0 )) s"; echo "$out" ) &
done
wait
echo "=== done $(date -u +%FT%TZ)"
