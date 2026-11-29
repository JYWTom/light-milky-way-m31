#!/bin/bash
# Experiment E5: joint (M_MW, M_LMC) grid, both fixed, for both PM solutions. N=1000 per cell.
cd "$(dirname "$0")/.."   # run from the repository root
PY=${PY:-python3}
OUT=results/lmc
mkdir -p $OUT
for preset in sawala wu; do
  for mw in 2 3 4 6 10; do
    for lmc in 5 10 15 20 25; do        # code units 1e10 Msun -> 0.5 ... 2.5 e11
      echo "== $preset M_MW=${mw}e11 M_LMC=${lmc}e10 $(date +%T)"
      $PY model/run_model.py --preset $preset --N 1000 --chunk 5 --mw $mw --set m_LMC_mean=$lmc m_LMC_sigma=1e-6 \
          --outdir $OUT --tag _lmc-$lmc 2>/dev/null | grep -E '"P_merge"|runtime'
    done
  done
done
echo DONE $(date +%T)
