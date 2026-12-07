#!/bin/bash
# T14 table k vs random k, family mode, 300 digits, c in [1, 1000001), every survivor tested (controller run)
KT=generator/target/release/kt.exe
KS="28223278691360029662 95815028503973011889 51448639579792535354 70929373847968432893 33307764368791269162 33525686338809223063"
i=0
for k in $KS; do
  for dep in 10 1e4 auto; do
    echo "=== t14_k${i}_$dep k=$k $(date -u +%FT%TZ)"
    $KT hunt family --k $k --digits 300 --c-lo 1 --c-hi 1000001 --depth $dep --max-tests 1000000000 --seed 14 --tag t14_k${i}_$dep
  done
  i=$((i+1))
done
echo "=== done $(date -u +%FT%TZ)"
