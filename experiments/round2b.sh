#!/bin/bash
# Round 2b (2026-11-26): c-M concentration runs (cm_grid.sh) re-run with remnant tracking at M_MW = 2 and 4 e11,
# where M33 can absorb the MW. Same N (2500), seeds and c values as cm_grid.sh.
cd "$(dirname "$0")/.."   # run from the repository root
PY=${PY:-python3}
O=results/round2/cm; mkdir -p $O
declare -A C=([2]=9.96 [4]=9.25)
for p in sawala wu; do for mw in 2 4; do
  echo "== $p M_MW=${mw}e11 c_MW=${C[$mw]} $(date +%T)"
  $PY model/run_model.py --preset $p --N 2500 --chunk 5 --mw $mw --set c_MW_mean=${C[$mw]} --outdir $O --tag _cDJ19 \
    | grep -E '"P_merge"|"P_merge_tracked"|runtime' || echo "FAILED $p $mw"
done; done
echo DONE $(date +%T)
