#!/bin/bash
# Round 6 (2026-11-29), independent grading round 1, point 1: the "most defensible" light-MW scenario of round5.sh /
# round5b.sh (M_MW = 2e11 fixed, M33 = 3.6 +/- 0.83e11 as M200c, 20 Gyr, both presets, N = 2500, grid.sh seeds)
# rerun with M31 at the mass the Local Group budget requires for a light MW: M_LG = 3.2 (+1.2/-0.9)e12 (Sawala et al.
# 2023) minus M_MW (0.2e12) and the fiducial M_M33 + M_LMC (0.45e12; paper Sect. 3.7), i.e. 0.65e12, gives M31 = 2.6e12
# (not the 3.6e11 M33 of this scenario); sigma = 1.05e12 (mean of the asymmetric errors),
# truncated at +/-2 sigma like every input. c_MW = 10 (code default), 15, 20, 30 (+/- 2). Only M31's mass differs
# from round5.sh / round5b.sh (and from round2.sh R1 for c_MW = 10, apart from M33's mass).
cd "$(dirname "$0")/.."   # run from the repository root
PY=${PY:-python3}
O=results/round6/t20; mkdir -p $O
for c in 10 15 20 30; do
  for p in sawala wu; do
    echo "== $p c_MW=$c $(date +%T)"
    $PY model/run_model.py --preset $p --N 2500 --chunk 5 --mw 2 --tend 20 \
        --set c_MW_mean=$c m_M33_mean=36 m_M33_sigma=8.3 m_M31_mean=260 m_M31_sigma=105 \
        --outdir $O --tag _cMW-${c}_m33-36_m31-260 | grep -E '"P_merge"|"P_merge_tracked"|runtime' || echo "FAILED $p c=$c"
  done
done
echo DONE $(date +%T)
