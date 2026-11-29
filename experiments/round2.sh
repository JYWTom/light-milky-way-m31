#!/bin/bash
# Round-2 runs (2026-11-26), in response to the first independent review.
# Every run uses run_model.py with remnant tracking (track_remnants, bookkeeping only) and the same N and
# seeds as the experiment it extends, changing ONE input at a time, so comparisons are paired.
#   R1  20-Gyr integration (--tend 20), M_MW = 2,3,4,6,10 e11, both presets, N = 2500 (= grid.sh samples;
#       the first 10 Gyr are identical to grid.sh, which is checked).
#   R2  M33 mass 1.0 +/- 0.33 e11 (fiducial 3.0 +/- 1.0, same fractional width), M_MW = 2,4,6,10, N = 2500.
#   R3  LMC cells M_LMC = 1.25, 1.75, 1.9 e11 (new) and 0.5..2.5 (re-run with tracking) on the lmc_grid.sh
#       plane, N = 1000 (= lmc_grid.sh samples). New LMC values at all M_MW; re-runs only at M_MW <= 4,
#       where absorption by the LMC or M33 occurs.
#   R4  S25 -> W26 one-input-at-a-time decomposition: S25 inputs with only (i) the W26 M31 PM, (ii) the W26
#       M33 PM, (iii) c_M31 = 15 +/- 2.5; M_MW = 2,4,6,10, N = 2500.
#   R5  compact light MW: M_MW = 2e11 with c_MW = 15, 20, 30 (sigma 2), both presets, N = 2500.
#   R6  robustness variants (robust.sh) re-run with tracking at M_MW = 2 and 4 e11, N = 1000.
#   R7  MW x M31 grid (timing_grid.sh) re-run with tracking at M_MW = 2 and 4 e11, N = 1000.
#   (R6/R7: the round-1 "artefact correction" removed every merger with M_LMC > M_MW whose MW-M31 and
#    LMC-MW merger times coincide; the validation run showed that this flags mostly genuine MW-M31 mergers.)
cd "$(dirname "$0")/.."   # run from the repository root
PY=${PY:-python3}
O=results/round2
mkdir -p $O/t20 $O/m33 $O/lmc $O/decomp $O/compact $O/robust $O/timing
go () { # outdir, then run_model args
  out=$1; shift
  echo "== $* $(date +%T)"
  $PY model/run_model.py --chunk 5 --outdir $out "$@" | grep -E '"P_merge"|"P_merge_tracked"|runtime' || echo "FAILED $*"
}
W31="pm_ra_cosdec_M31_mean=45.9 pm_ra_cosdec_M31_sigma=8.1 pm_dec_M31_mean=-20.5 pm_dec_M31_sigma=6.6"
W33="pm_ra_cosdec_M33_mean=30.6 pm_ra_cosdec_M33_sigma=5.7 pm_dec_M33_mean=19.0 pm_dec_M33_sigma=5.7"

# R1
for p in sawala wu; do for mw in 2 3 4 6 10; do go $O/t20 --preset $p --N 2500 --mw $mw --tend 20; done; done
# R2
for p in sawala wu; do for mw in 2 4 6 10; do
  go $O/m33 --preset $p --N 2500 --mw $mw --set m_M33_mean=10 m_M33_sigma=3.333 --tag _m33-10; done; done
# R5
for p in sawala wu; do for c in 15 20 30; do
  go $O/compact --preset $p --N 2500 --mw 2 --set c_MW_mean=$c --tag _cMW-$c; done; done
# R4
for mw in 2 4 6 10; do
  go $O/decomp --preset sawala --N 2500 --mw $mw --set $W31 --tag _onlyM31PM
  go $O/decomp --preset sawala --N 2500 --mw $mw --set $W33 --tag _onlyM33PM
  go $O/decomp --preset sawala --N 2500 --mw $mw --set c_M31_mean=15 c_M31_sigma=2.5 --tag _onlycM31
done
# R3 (code units 1e10 Msun)
for p in sawala wu; do
  for mw in 2 3 4 6 10; do for lmc in 12.5 17.5 19; do
    go $O/lmc --preset $p --N 1000 --mw $mw --set m_LMC_mean=$lmc m_LMC_sigma=1e-6 --tag _lmc-$lmc; done; done
  for mw in 2 3 4; do for lmc in 5 10 15 20 25; do
    go $O/lmc --preset $p --N 1000 --mw $mw --set m_LMC_mean=$lmc m_LMC_sigma=1e-6 --tag _lmc-$lmc; done; done
done
# R6
for p in sawala wu; do for mw in 2 4; do
  go $O/robust --preset $p --N 1000 --mw $mw --tag _base
  go $O/robust --preset $p --N 1000 --mw $mw --tag _dfhier --df hierarchical
  go $O/robust --preset $p --N 1000 --mw $mw --tag _dfnone --df none
  go $O/robust --preset $p --N 1000 --mw $mw --tag _merge10 --thresh 10
  go $O/robust --preset $p --N 1000 --mw $mw --tag _merge30 --thresh 30
  go $O/robust --preset $p --N 1000 --mw $mw --tag _soft10 --soft 10
  go $O/robust --preset $p --N 1000 --mw $mw --tag _soft30 --soft 30
  go $O/robust --preset $p --N 1000 --mw $mw --tag _lmc1 --set m_LMC_mean=10
  go $O/robust --preset $p --N 1000 --mw $mw --tag _lmc2 --set m_LMC_mean=20
  go $O/robust --preset $p --N 1000 --mw $mw --tag _noclip --clip 1000000000
done; done
# R7
for p in sawala wu; do for mw in 2 4; do for m31 in 100 150 200 250 300 350; do
  go $O/timing --preset $p --N 1000 --mw $mw --set m_M31_mean=$m31 m_M31_sigma=1e-6 --tag _m31-$m31
done; done; done
echo DONE $(date +%T)
