#!/bin/bash
# Rerun of E5 cells that failed to save on 2026-11-23 (NFS home over quota).
cd "$(dirname "$0")/.."   # run from the repository root
PY=${PY:-python3}
OUT=results/lmc
mkdir -p $OUT
run () { echo "== wu M_MW=${1}e11 M_LMC=${2}e10 $(date +%T)"
  $PY model/run_model.py --preset wu --N 1000 --chunk 5 --mw $1 --set m_LMC_mean=$2 m_LMC_sigma=1e-6 --outdir $OUT --tag _lmc-$2 2>&1 | grep -E '"P_merge"|runtime|Error|error'; }
for lmc in 15 20 25; do run 3 $lmc; done
for mw in 4 6 10; do for lmc in 5 10 15 20 25; do run $mw $lmc; done; done
echo DONE $(date +%T)
