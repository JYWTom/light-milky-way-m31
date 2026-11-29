#!/bin/bash
# Experiment E4: robustness of P_merge(M_MW) to model choices. Usage: ./robust.sh <preset>
# N=1000 per point (binomial 1-sigma <= 1.6%). Baseline = proportional DF, softening 20, merger 20 kpc, clip 2 sigma.
cd "$(dirname "$0")/.."   # run from the repository root
PRESET=$1
PY=${PY:-python3}
OUT=results/robust
mkdir -p $OUT
run () { # tag, extra args
  tag=$1; shift
  for mw in 2 4 5 6 10; do
    echo "== $PRESET $tag M_MW=${mw}e11 $(date +%T)"
    $PY model/run_model.py --preset $PRESET --N 1000 --chunk 5 --mw $mw --outdir $OUT --tag _$tag "$@" 2>/dev/null | grep -E '"P_merge"|runtime'
  done
}
run base
run dfhier  --df hierarchical
run dfnone  --df none
run merge10 --thresh 10
run merge30 --thresh 30
run soft10  --soft 10
run soft30  --soft 30
run lmc1    --set m_LMC_mean=10   # LMC 1.0e11 (+/-0.5)
run lmc2    --set m_LMC_mean=20   # LMC 2.0e11 (+/-0.5)
run noclip  --clip 1000000000
echo DONE $(date +%T)
