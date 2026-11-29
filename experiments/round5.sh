#!/bin/bash
# Round 5 (2026-11-29), the author's check H1: Corbelli et al. (2014) give M33's halo as M_h = 4.3 +/- 1.0e11 within R_vir
# (Delta ~ 95 x critical); as M200c (what the code uses) this is 3.57e11 (my_checks.py). This reruns the "most
# defensible" scenario (M_MW = 2e11, c_MW = 20 +/- 2, 20 Gyr, both presets, N = 2500, grid.sh seeds) with
# M33 = 3.6 +/- 0.83e11 (Corbelli's fractional width). Only the M33 mass changes relative to round3b.sh;
# M33's concentration stays at the code default (10 +/- 2).
cd "$(dirname "$0")/.."   # run from the repository root
PY=${PY:-python3}
O=results/round5/t20; mkdir -p $O
for p in sawala wu; do
  echo "== $p $(date +%T)"
  $PY model/run_model.py --preset $p --N 2500 --chunk 5 --mw 2 --tend 20 --set c_MW_mean=20 m_M33_mean=36 m_M33_sigma=8.3 \
      --outdir $O --tag _cMW-20_m33-36 | grep -E '"P_merge"|"P_merge_tracked"|runtime' || echo "FAILED $p"
done
echo DONE $(date +%T)
