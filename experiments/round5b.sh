#!/bin/bash
# Round 5b (2026-11-29), the author's check H1 continued: the rest of the "most defensible" scenario at M33's
# Corbelli et al. (2014) mass converted to M200c (3.6 +/- 0.83e11; see round5.sh). Same as round5.sh but for
# c_MW = 15 and 30 (+/- 2), so the c_MW = 15-30 range in the abstract and Conclusions can be restated.
# M_MW = 2e11, 20 Gyr, both presets, N = 2500, grid.sh seeds; only c_MW differs from round5.sh.
cd "$(dirname "$0")/.."   # run from the repository root
PY=${PY:-python3}
O=results/round5/t20; mkdir -p $O
for c in 15 30; do
  for p in sawala wu; do
    echo "== $p c_MW=$c $(date +%T)"
    $PY model/run_model.py --preset $p --N 2500 --chunk 5 --mw 2 --tend 20 --set c_MW_mean=$c m_M33_mean=36 m_M33_sigma=8.3 \
        --outdir $O --tag _cMW-${c}_m33-36 | grep -E '"P_merge"|"P_merge_tracked"|runtime' || echo "FAILED $p c=$c"
  done
done
echo DONE $(date +%T)
