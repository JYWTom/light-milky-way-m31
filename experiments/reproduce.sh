#!/bin/bash
# Step 1 of the project: reproduce published numbers before changing anything.
# Sawala+2025 Fig.2 / text (N=2500 variants): 2-body ~44%, +M33 ~63%, +LMC ~37%, 4-body ~50-54%.
# Wu+2026 fiducial 4-body: 90%.
cd "$(dirname "$0")/.."   # run from the repository root
PY=${PY:-python3}
set -e
for g in "MW M31" "MW M31 M33" "MW M31 LMC" "MW M31 M33 LMC"; do
  $PY model/run_model.py --preset sawala --galaxies $g --N 2500 2>/dev/null | grep -E '"P_merge"|median|runtime'
done
$PY model/run_model.py --preset wu --galaxies MW M31 M33 LMC --N 2500 2>/dev/null | grep -E '"P_merge"|median|runtime'
echo DONE
