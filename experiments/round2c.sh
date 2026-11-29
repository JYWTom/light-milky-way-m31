#!/bin/bash
# Round 2c (2026-11-26), follow-up to R5 (compact light MW raised P strongly):
#   (a) c_MW = 20 (sigma 2) at M_MW = 4, 6, 10 e11, so the light/heavy contrast can be compared at the same concentration;
#   (b) a "consistently light" system: M_MW = 2e11 with c_MW = 20 AND M33 = 1.0 +/- 0.33 e11.
# Both presets, N = 2500, grid.sh seeds. Starts only after round2.sh has finished (avoids oversubscribing the cores).
cd "$(dirname "$0")/.."   # run from the repository root
PY=${PY:-python3}
until grep -q DONE results/round2/round2_log.txt; do sleep 30; done
O=results/round2/compact; mkdir -p $O
go () { out=$1; shift; echo "== $* $(date +%T)"; $PY model/run_model.py --chunk 5 --outdir $out "$@" | grep -E '"P_merge"|"P_merge_tracked"|runtime' || echo "FAILED $*"; }
for p in sawala wu; do
  for mw in 4 6 10; do go $O --preset $p --N 2500 --mw $mw --set c_MW_mean=20 --tag _cMW-20; done
  go $O --preset $p --N 2500 --mw 2 --set c_MW_mean=20 m_M33_mean=10 m_M33_sigma=3.333 --tag _cMW-20_m33-10
done
echo DONE $(date +%T)
