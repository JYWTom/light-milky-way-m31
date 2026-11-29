"""Round 3 (2026-11-26): why is the S25 20-Gyr curve non-monotonic (P(<20) = 0.61 at 2e11, 0.43 at 6e11)?
Splits the 20-Gyr runs (results/round2/t20, N = 2500) by the fate of the LMC: early LMC-MW merger (< 5 Gyr, the LMC is
absorbed by the MW and no longer pulls on it) versus not. Tracked MW-M31 mergers (tracked.py). No new orbits."""
import os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # repository root
sys.path.insert(0, os.path.join(ROOT, 'model'))
os.chdir(ROOT)                                                       # paths below are relative to the root
import glob, json, os
import numpy as np
DT = 0.001
out = {}
for f in sorted(glob.glob('results/round2/t20/*.npz')):
    s = json.load(open(f[:-4] + '.json')); d = np.load(f)
    tr = d['idx_merger_M31_MW_tracked']; m20 = (tr > 0) & (tr * DT < 20 - 1e-9); m10 = (tr > 0) & (tr * DT < 10 - 1e-9)
    il = d['idx_merger_LMC_MW']; early = (il > 0) & (il * DT < 5)
    t = tr[m20] * DT
    r = dict(frac_LMC_early=float(early.mean()),
             P20_LMC_early=float(m20[early].mean()) if early.any() else None,
             P20_LMC_late=float(m20[~early].mean()) if (~early).any() else None,
             P10_LMC_early=float(m10[early].mean()) if early.any() else None,
             P10_LMC_late=float(m10[~early].mean()) if (~early).any() else None,
             median_t_within20=float(np.median(t)), median_t_within10=float(np.median(tr[m10] * DT)),
             frac_merging_10_20=float((m20 & ~m10).mean()))
    key = f"{s['preset']}|{s['M_MW_fixed_1e11']:g}"; out[key] = r
    print(key, {k: (round(v, 3) if v is not None else None) for k, v in r.items()})
json.dump(out, open('results/round2/lmc_fate_t20.json', 'w'), indent=1)
