#!/bin/bash
# Experiment E3b: P_merge on a (M_MW, M_M31) grid with both masses fixed, for both PM solutions.
# Lets us evaluate P along curves of constant Local Group mass (timing-argument / LG-mass constraints).
cd "$(dirname "$0")/.."   # run from the repository root
PY=${PY:-python3}
OUT=results/timing
mkdir -p $OUT
for preset in sawala wu; do
  for mw in 2 4 6 10; do
    for m31 in 100 150 200 250 300 350; do     # code units 1e10 Msun -> 1.0 ... 3.5 e12
      echo "== $preset M_MW=${mw}e11 M_M31=${m31}e10 $(date +%T)"
      $PY model/run_model.py --preset $preset --N 1000 --chunk 5 --mw $mw --set m_M31_mean=$m31 m_M31_sigma=1e-6 \
          --outdir $OUT --tag _m31-$m31 2>/dev/null | grep -E '"P_merge"|runtime'
    done
  done
done
echo DONE $(date +%T)
