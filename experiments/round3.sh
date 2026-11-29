#!/bin/bash
# Round 3 (2026-11-26), in response to the second independent review. N = 2500, grid.sh seeds.
#   S1  M33 mass sensitivity at M_MW = 2e11: M33 = 2.0 +/- 0.67 and 4.3 +/- 1.0 e11 (Corbelli+2014 rotation-curve
#       value), each with c_MW = 10 (fiducial) and c_MW = 20; both presets. (1.0 and 3.0 e11 exist from rounds 1-2.)
#   S2  S25 inputs with the W26 M31 AND M33 proper motions (c_M31 kept at S25's 10 +/- 2), M_MW = 2, 4, 6, 10 e11.
cd "$(dirname "$0")/.."   # run from the repository root
PY=${PY:-python3}
O=results/round3; mkdir -p $O/m33 $O/decomp
go () { out=$1; shift; echo "== $* $(date +%T)"; $PY model/run_model.py --chunk 5 --outdir $out "$@" | grep -E '"P_merge"|"P_merge_tracked"|runtime' || echo "FAILED $*"; }
W31="pm_ra_cosdec_M31_mean=45.9 pm_ra_cosdec_M31_sigma=8.1 pm_dec_M31_mean=-20.5 pm_dec_M31_sigma=6.6"
W33="pm_ra_cosdec_M33_mean=30.6 pm_ra_cosdec_M33_sigma=5.7 pm_dec_M33_mean=19.0 pm_dec_M33_sigma=5.7"
for mw in 2 4 6 10; do go $O/decomp --preset sawala --N 2500 --mw $mw --set $W31 $W33 --tag _M31PM+M33PM; done
for p in sawala wu; do
  go $O/m33 --preset $p --N 2500 --mw 2 --set m_M33_mean=20 m_M33_sigma=6.667 --tag _m33-20
  go $O/m33 --preset $p --N 2500 --mw 2 --set m_M33_mean=43 m_M33_sigma=10 --tag _m33-43
  go $O/m33 --preset $p --N 2500 --mw 2 --set c_MW_mean=20 m_M33_mean=20 m_M33_sigma=6.667 --tag _cMW-20_m33-20
  go $O/m33 --preset $p --N 2500 --mw 2 --set c_MW_mean=20 m_M33_mean=43 m_M33_sigma=10 --tag _cMW-20_m33-43
done
echo DONE $(date +%T)
