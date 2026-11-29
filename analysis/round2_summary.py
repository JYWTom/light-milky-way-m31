"""Round 2 (2026-11-26): tabulate the runs of round2.sh / round2b.sh. Writes results/round2/round2_summary.json.

All probabilities use the remnant-tracked bookkeeping (tracked.py) unless labelled raw. Baselines for paired
comparisons are the tracked 10-Gyr part of the 20-Gyr runs (same seeds and N = 2500 as grid.sh) at M_MW <= 4, and
the raw grid.sh values at M_MW >= 6 (exact there).
"""
import os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # repository root
sys.path.insert(0, os.path.join(ROOT, 'model'))
os.chdir(ROOT)                                                       # paths below are relative to the root
import glob, json, os
import numpy as np
import tracked as tk

HERE = ROOT
R2 = os.path.join(HERE, 'results', 'round2')
G = os.path.join(HERE, 'results', 'grid')
out = {}

def base(preset, mw):
    f20 = os.path.join(R2, 't20', f'{preset}_MW-M31-M33-LMC_N2500_mw{mw:g}_t20.npz')
    if os.path.exists(f20):
        return tk.p_merge(f20, 10.0)
    return tk.p_merge(os.path.join(G, f'{preset}_MW-M31-M33-LMC_N2500_mw{mw:g}.npz'))

# ---- R1: 20-Gyr integrations
print('R1  20-Gyr runs: P(<10) grid raw | P(<10) raw, tracked | P(<14) | P(<20) | MW absorbed by M33/LMC (any time) | median t (tracked mergers)')
out['t20'] = {}
for f in sorted(glob.glob(os.path.join(R2, 't20', '*.npz'))):
    d = np.load(f); s = json.load(open(f[:-4] + '.json'))
    preset, mw = s['preset'], s['M_MW_fixed_1e11']
    g = np.load(os.path.join(G, f'{preset}_MW-M31-M33-LMC_N2500_mw{mw:g}.npz'))
    raw10 = tk.p_merge(f, 10.0, tracked=False)
    same = bool(np.array_equal(np.where((d['idx_merger_M31_MW'] > 0) & (d['idx_merger_M31_MW'] < 10000), d['idx_merger_M31_MW'], -1),
                               np.where(g['idx_merger_M31_MW'] > 0, g['idx_merger_M31_MW'], -1)))
    tr = d['idx_merger_M31_MW_tracked']; t = tr[tr > 0] * tk.DT
    absorbed = float(np.isin(d['absorber_of_MW'], [2, 3]).mean())
    r = dict(P10_grid_raw=float((g['idx_merger_M31_MW'] > 0).mean()), P10_raw=raw10, identical_to_grid=same,
             P10=tk.p_merge(f, 10), P14=tk.p_merge(f, 14), P20=tk.p_merge(f, 20),
             absorbed_by_M33=float((d['absorber_of_MW'] == 3).mean()), absorbed_by_LMC=float((d['absorber_of_MW'] == 2).mean()),
             median_t_merge=float(np.median(t)) if len(t) else None, runtime_s=s['runtime_s'])
    out['t20'][f'{preset}|{mw:g}'] = r
    print(f"  {preset:6s} {mw:4g}  {r['P10_grid_raw']:.3f} | {r['P10_raw']:.3f} {r['P10']:.3f} (same={same}) | {r['P14']:.3f} | {r['P20']:.3f} |"
          f" M33 {r['absorbed_by_M33']:.4f} LMC {r['absorbed_by_LMC']:.4f} | {r['median_t_merge']}")

# ---- 10-Gyr artefact accounting at the grid masses (from the 20-Gyr runs, first 10 Gyr)
print('\nArtefact at 10 Gyr: raw P, tracked P, M33-absorption counted as merger by raw code, of which remnant merges with M31 < 10 Gyr')
out['artefact10'] = {}
for f in sorted(glob.glob(os.path.join(R2, 't20', '*.npz'))):
    d = np.load(f); s = json.load(open(f[:-4] + '.json'))
    raw = (d['idx_merger_M31_MW'] > 0) & (d['idx_merger_M31_MW'] < 10000)
    trk = (d['idx_merger_M31_MW_tracked'] > 0) & (d['idx_merger_M31_MW_tracked'] < 10000)
    ab = raw & np.isin(d['absorber_of_MW'], [2, 3])
    # round-1 "correction": removed mergers with M_LMC > M_MW whose MW-M31 and LMC-MW merger times coincide
    g = np.load(os.path.join(G, f"{s['preset']}_MW-M31-M33-LMC_N2500_mw{s['M_MW_fixed_1e11']:g}.npz"))
    old = (g['idx_merger_M31_MW'] > 0) & (g['t_m_M31_MW'] == g['t_m_LMC_MW']) & (g['sample_masses'][:, 2] > g['sample_masses'][:, 0])
    oldabs = np.unique(d['absorber_of_MW'][old], return_counts=True)
    r = dict(P_raw=float(raw.mean()), P_tracked=float(trk.mean()), frac_absorbed_counted=float(ab.mean()),
             frac_absorbed_then_merged=float((ab & trk).mean()), round1_corrected=float((raw & ~old).mean()),
             round1_flagged=float(old.mean()), round1_flagged_absorber={int(k): int(v) for k, v in zip(*oldabs)})
    out['artefact10'][f"{s['preset']}|{s['M_MW_fixed_1e11']:g}"] = r
    print(f"  {s['preset']:6s} {s['M_MW_fixed_1e11']:4g} raw {r['P_raw']:.4f} tracked {r['P_tracked']:.4f} absorbed {r['frac_absorbed_counted']:.4f}"
          f" (then merged {r['frac_absorbed_then_merged']:.4f}) | round-1 corrected {r['round1_corrected']:.4f}, flagged {r['round1_flagged']:.4f}"
          f" by absorber {r['round1_flagged_absorber']}")

def table(sub, label, tagf):
    print(f'\n{label}')
    res = {}
    for f in sorted(glob.glob(os.path.join(R2, sub, '*.npz'))):
        s = json.load(open(f[:-4] + '.json'))
        tag = os.path.basename(f)[:-4].split(f"_mw{s['M_MW_fixed_1e11']:g}")[1]
        p = tk.p_merge(f); b = base(s['preset'], s['M_MW_fixed_1e11'])
        res[f"{s['preset']}|{s['M_MW_fixed_1e11']:g}|{tag}"] = dict(P=p, err=tk.binom(p, s['N_s']), baseline=b, N=s['N_s'])
        print(f"  {s['preset']:6s} {s['M_MW_fixed_1e11']:4g} {tag:14s} P = {p:.3f} +/- {tk.binom(p, s['N_s']):.3f}   (baseline {b:.3f})")
    return res

out['m33'] = table('m33', 'R2  M33 = 1.0 +/- 0.33 e11 vs fiducial 3 +/- 1', None)
out['compact'] = table('compact', 'R5  compact light MW (M_MW = 2e11), c_MW = 15/20/30 vs 10', None)
out['decomp'] = table('decomp', 'R4  S25 inputs with one W26 input (baseline = S25)', None)
for mw in (2, 4, 6, 10):
    print(f"      W26 baseline at {mw}: {base('wu', mw):.3f}")
out['decomp_W26_baseline'] = {str(mw): base('wu', mw) for mw in (2, 4, 6, 10)}
out['cm'] = table('cm', 'R2b c-M concentration (tracked), baseline = fixed c = 10', None)

# ---- LMC stream range at fixed M_MW (from plot_lmc's summary, which prefers tracked runs)
lmc = json.load(open(os.path.join(HERE, 'results', 'lmc', 'lmc_grid_summary.json')))
print('\nLMC plane at stream-based masses (1.0-1.9 e11): P per cell')
out['lmc_stream'] = {}
for preset in ('sawala', 'wu'):
    for mw in (2.0, 3.0, 4.0):
        vals = {l: lmc.get(f'{preset}|{mw}|{l}') for l in (1.0, 1.25, 1.5, 1.75, 1.9, 2.0)}
        out['lmc_stream'][f'{preset}|{mw:g}'] = {str(k): (v[0] if v else None) for k, v in vals.items()}
        print(f"  {preset:6s} {mw:g}: " + '  '.join(f"{k}: {v[0]:.3f}" if v else f"{k}: -" for k, v in vals.items()))

json.dump(out, open(os.path.join(R2, 'round2_summary.json'), 'w'), indent=1)
