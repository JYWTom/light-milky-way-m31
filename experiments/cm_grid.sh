#!/bin/bash
# Robustness: MW concentration from the Diemer & Joyce (2019) c-M relation (COLOSSUS 'diemer19', 200c, z=0,
# planck18) instead of the fixed 10 +/- 2; scatter kept at +/-2. Same N and seeds as grid.sh, so paired with Fig. 1.
cd "$(dirname "$0")/.."   # run from the repository root
PY=${PY:-python3}
declare -A C=([2]=9.96 [4]=9.25 [6]=8.85 [10]=8.35)
for preset in sawala wu; do
  for mw in 2 4 6 10; do
    echo "== $preset M_MW=${mw}e11 c_MW=${C[$mw]} $(date +%T)"
    $PY model/run_model.py --preset $preset --N 2500 --chunk 5 --mw $mw --set c_MW_mean=${C[$mw]} \
        --outdir results/cm --tag _cDJ19 2>/dev/null | grep -E '"P_merge"|runtime' || echo "FAILED $preset $mw"
  done
done
echo DONE $(date +%T)
