#!/bin/bash
# T43: where kt's whole-PC rate falls off (see TESTS.md, T43). Run from the repo root on an otherwise idle PC:
#   bash logs/t43.sh SCRATCH_FOLDER > logs/t43.log 2>&1
echo "=== T43 $(date -u +%FT%TZ)"
py -3.11 software/t43_cliff.py --work "$1"
echo "=== done $(date -u +%FT%TZ)"
