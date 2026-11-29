#!/bin/bash
# Round 3b (2026-11-26): the paper's "most defensible" light-MW scenario integrated to 20 Gyr:
# M_MW = 2e11, c_MW = 20 +/- 2, M33 = 4.3 +/- 1.0e11 (Corbelli+2014), other inputs as published; both presets;
# N = 2500, grid.sh seeds. The first 10 Gyr must reproduce results/round3/m33/*_cMW-20_m33-43 exactly (checked).
cd "$(dirname "$0")/.."   # run from the repository root
PY=${PY:-python3}
O=results/round3/t20; mkdir -p $O
for p in sawala wu; do
  echo "== $p $(date +%T)"
  $PY model/run_model.py --preset $p --N 2500 --chunk 5 --mw 2 --tend 20 --set c_MW_mean=20 m_M33_mean=43 m_M33_sigma=10 \
      --outdir $O --tag _cMW-20_m33-43 | grep -E '"P_merge"|"P_merge_tracked"|runtime' || echo "FAILED $p"
done
echo DONE $(date +%T)
