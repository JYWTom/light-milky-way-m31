"""Round 2 (2026-11-26): merger probabilities with the remnant-tracked bookkeeping (run_model.track_remnants).

Runs made before round 2 do not contain the tracked merger index. For them the raw value is exact when no third
body can outweigh the MW, i.e. M_MW >= 5e11 at the fiducial M33 (3 +/- 1, clipped at 2 sigma) and LMC (<= 2.5)
masses; all lighter cells used in the paper were re-run with tracking (experiments/round2.sh) and are read from results/round2.
"""
import os
import numpy as np
DT = 0.001   # Gyr, as in sawala_core

def p_merge(npz, horizon=10.0, tracked=True):
    d = np.load(npz)
    if tracked and 'idx_merger_M31_MW_tracked' in d:
        i = d['idx_merger_M31_MW_tracked']
    else:
        i = d['idx_merger_M31_MW']
    # strict '<': a 10-Gyr run records removals at step indices <= 9999 (t < 10 Gyr); a longer run can record one at
    # index 10000 (t = 10.000 Gyr), which the 10-Gyr run never integrates (round 3 fix)
    return float(((i > 0) & (i * DT < horizon - 1e-9)).mean())

def has_tracking(npz):
    return 'idx_merger_M31_MW_tracked' in np.load(npz)

def pick(round2_path, old_path):
    """Prefer the tracked round-2 re-run when it exists."""
    return round2_path if os.path.exists(round2_path) else old_path

def binom(p, n):
    return float(np.sqrt(p * (1 - p) / n))
