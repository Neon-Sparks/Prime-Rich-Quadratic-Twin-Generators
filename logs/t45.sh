#!/bin/bash
# T45: timing trial of batched squarings on the graphics card (see TESTS.md, T45).
# Build first (cargo build --release in generator/kt-gpu-spike), then run from the repo root on an
# otherwise idle PC:
#   bash logs/t45.sh > logs/t45.log 2>&1
X=generator/kt-gpu-spike/target/release/kt-gpu-spike.exe
echo "=== T45 $(date -u +%FT%TZ)"
nvidia-smi --query-gpu=name,driver_version,power.draw,temperature.gpu --format=csv,noheader
run() { # size, layout of the passes, work-group size, batch sizes
  size=$1; plan=$2; lws=$3; shift 3
  for b in "$@"; do
    echo "--- $size, batch $b $(date -u +%TZ)"
    $X check $size --plan $plan --lws $lws --b $b | tail -2
    $X time $size --plan $plan --lws $lws --b $b --steps 2000 --rounds 3 --power-secs 12 | tail -1
  done
}
run 10k 4,4,2:2 64 64 128 256 512 1024
run 50k 4,4,3:3 64 16 32 64 128 256
run 100k 4,4,4:3 64 8 16 32 64 128
nvidia-smi --query-gpu=power.draw,temperature.gpu --format=csv,noheader
echo "=== done $(date -u +%FT%TZ)"
