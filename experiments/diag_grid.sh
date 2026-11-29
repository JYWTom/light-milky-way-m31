#!/bin/bash
# Friction diagnostic on a subset of the MW x M31 timing grid (same seeds and N as timing_grid.sh).
cd "$(dirname "$0")/.."   # run from the repository root
PY=${PY:-python3}
for preset in sawala wu; do
  for mw in 2 4 10; do
    for m31 in 100 200 350; do
      echo "== $preset M_MW=${mw}e11 M_M31=${m31}e10 $(date +%T)"
      $PY analysis/diag_friction.py --preset $preset --mw $mw --m31 $m31 --N 1000 || echo "FAILED $preset $mw $m31"
    done
  done
done
echo DONE $(date +%T)
