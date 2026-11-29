#!/bin/bash
# Experiment E2: merger probability vs fixed Milky Way M200, for both proper-motion solutions.
# M_MW in units of 1e11 Msun; all other inputs sampled as in each preset (M31 mass 1.3 +/- 0.4 e12, etc.).
cd "$(dirname "$0")/.."   # run from the repository root
PY=${PY:-python3}
for preset in sawala wu; do
  for mw in 2 3 4 5 6 8 10 12 14; do
    echo "== $preset M_MW=${mw}e11  $(date +%T)"
    $PY model/run_model.py --preset $preset --N 2500 --chunk 5 --mw $mw --outdir results/grid 2>/dev/null | grep -E '"P_merge"|median|runtime'
  done
done
echo DONE $(date +%T)
