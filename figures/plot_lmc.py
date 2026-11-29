"""Figure 4 (E5): P_merge on the (M_MW, M_LMC) plane, both fixed; published LMC-mass ranges overlaid."""
import os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # repository root
sys.path.insert(0, os.path.join(ROOT, 'model'))
os.chdir(ROOT)                                                       # paths below are relative to the root
import glob, json, os, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42   # embed TrueType, not Type 3 (journal requirement)
matplotlib.rcParams['ps.fonttype'] = 42
import matplotlib.pyplot as plt
import matplotlib.patches
import tracked as tk

HERE = ROOT
LD = os.path.join(HERE, 'results', 'lmc')

R2 = os.path.join(HERE, 'results', 'round2', 'lmc')

def cell(npz):
    """Round 2: remnant-tracked P (tracked.py) where a tracked re-run exists, raw P otherwise (exact for M_MW >= 6,
    where neither the LMC nor M33 can outweigh the MW); also the fraction with an LMC-MW merger before 5 Gyr."""
    d = np.load(npz)
    lmc_early = ((d['idx_merger_LMC_MW'] > 0) & (d['t_m_LMC_MW'] < 5)).mean()
    absorbed = float(np.isin(d['absorber_of_MW'], [2, 3]).mean()) if 'absorber_of_MW' in d else None
    return tk.p_merge(npz), absorbed, float(lmc_early)

grid = {}
files = {}
for f in glob.glob(os.path.join(LD, '*_lmc-*.json')) + glob.glob(os.path.join(R2, '*_lmc-*.json')):
    s = json.load(open(f))
    lmc = float(re.search(r'_lmc-([\d.]+)\.json$', f).group(1)) / 10.0       # -> 1e11 Msun
    key = (s['preset'], float(s['M_MW_fixed_1e11']), round(lmc, 3))
    if key in files and files[key].startswith(R2):
        continue                                   # keep the tracked round-2 re-run
    files[key] = f
for key, f in files.items():
    grid[key] = cell(f[:-5] + '.npz')

MW = [2, 3, 4, 6, 10]; LMC = [0.5, 1.0, 1.25, 1.5, 1.75, 1.9, 2.0, 2.5]
xe = np.array([1.5, 2.5, 3.5, 5, 8, 12]); ye = np.array([0.25, 0.75, 1.125, 1.375, 1.625, 1.825, 1.95, 2.25, 2.75])
fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.3), sharey=True, layout='constrained')
for ax, preset, title in zip(axes, ('sawala', 'wu'), ('S25 proper motions', 'W26 proper motions')):
    Z = np.full((len(LMC), len(MW)), np.nan)
    for i, l in enumerate(LMC):
        for j, mw in enumerate(MW):
            v = grid.get((preset, float(mw), round(l, 3)))
            if v: Z[i, j] = v[0]
    im = ax.pcolormesh(xe, ye, Z, cmap='inferno', vmin=0, vmax=1, shading='flat')
    for i, l in enumerate(LMC):
        for j, mw in enumerate(MW):
            if np.isfinite(Z[i, j]):
                ax.text((xe[j] + xe[j+1]) / 2, (ye[i] + ye[i+1]) / 2, f'{Z[i,j]:.2f}', ha='center', va='center',
                        fontsize=5.5 if ye[i+1] - ye[i] < 0.2 else 6.5,
                        color='white' if Z[i, j] < 0.55 else 'black')
    # published LMC masses from streams: Erkal+19 1.38 (+0.27/-0.24); Vasiliev+21 1.3+/-0.3; Shipp+21 1.4-1.9.
    # Round 2: bracket the full quoted interval 1.0-1.9 (Vasiliev 1 sigma low end to Shipp upper end) with cyan lines;
    # the dashed line is Erkal's central value.
    ax.add_patch(matplotlib.patches.Rectangle((1.55, 0.75), 10.4, 1.2, fill=False, ec='cyan', lw=1.6))  # cells 1.0-1.9
    ax.axhline(1.38, color='cyan', lw=1, ls='--')
    # LMC heavier than MW
    mwx = np.linspace(1.5, 12, 50); ax.plot(mwx, mwx, color='w', lw=0.8, ls=':')
    ax.set_xlim(1.5, 12); ax.set_ylim(0.25, 2.75); ax.set_xticks(MW); ax.set_yticks([0.5, 1.0, 1.5, 2.0, 2.5])
    ax.set_title(title, fontsize=9); ax.set_xlabel(r'$M_{200}^{\rm MW}$ [$10^{11}\,M_\odot$]')
axes[0].set_ylabel(r'$M_{\rm LMC}$ [$10^{11}\,M_\odot$]')
fig.colorbar(im, ax=axes, label=r'$P_{\rm merge}$ (10 Gyr)', shrink=0.9)
for ext in ('pdf', 'png'):
    fig.savefig(os.path.join(HERE, 'figures', f'fig4_mw_lmc_plane.{ext}'), dpi=200)

for preset in ('sawala', 'wu'):
    print(f"\n{preset.upper()}  P_merge tracked [frac MW absorbed by LMC/M33; -1 = untracked run] {{LMC merged <5 Gyr}}")
    print('M_LMC\\M_MW ' + ''.join(f'{mw:>22}' for mw in MW))
    for l in LMC:
        print(f'{l:9.2f}  ' + ''.join(
            (lambda v: f'{v[0]:.3f} [{v[1] if v[1] is not None else -1:.3f}] {{{v[2]:.2f}}}' if v else ' -')(grid.get((preset, float(mw), round(l, 3)))).rjust(22) for mw in MW))
json.dump({f'{k[0]}|{k[1]}|{k[2]}': v for k, v in grid.items()}, open(os.path.join(LD, 'lmc_grid_summary.json'), 'w'), indent=1)
