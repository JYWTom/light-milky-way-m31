#!/bin/bash
# Round 4 (2026-11-26), in response to the third independent review: the "most defensible" light-MW scenario at
# c_MW = 15 and 30 (c = 20 is in round3b), M_MW = 2e11, M33 = 4.3 +/- 1.0e11 (Corbelli+2014), 20 Gyr, both presets,
# N = 2500, grid.sh seeds.
cd "$(dirname "$0")/.."   # run from the repository root
PY=${PY:-python3}
O=results/round4/t20; mkdir -p $O
for p in sawala wu; do for c in 15 30; do
  echo "== $p c=$c $(date +%T)"
  $PY model/run_model.py --preset $p --N 2500 --chunk 5 --mw 2 --tend 20 --set c_MW_mean=$c m_M33_mean=43 m_M33_sigma=10 \
      --outdir $O --tag _cMW-${c}_m33-43 | grep -E '"P_merge"|"P_merge_tracked"|runtime' || echo "FAILED $p $c"
done; done
echo DONE $(date +%T)
