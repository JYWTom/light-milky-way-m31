"""Figure 4 (E5): P_merge on the (M_MW, M_LMC) plane, both fixed; published LMC-mass ranges overlaid."""
import glob, json, os, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42   # embed TrueType, not Type 3 (journal requirement)
matplotlib.rcParams['ps.fonttype'] = 42
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
LD = os.path.join(HERE, 'results', 'lmc')

def corrected(npz):
    d = np.load(npz)
    mm = d['idx_merger_M31_MW'] > 0
    spur = mm & (d['t_m_M31_MW'] == d['t_m_LMC_MW']) & (d['sample_masses'][:, 2] > d['sample_masses'][:, 0])
    lmc_early = ((d['idx_merger_LMC_MW'] > 0) & (d['t_m_LMC_MW'] < 5)).mean()
    return (mm & ~spur).mean(), spur.mean(), lmc_early

grid = {}
for f in glob.glob(os.path.join(LD, '*_lmc-*.json')):
    s = json.load(open(f))
    lmc = int(re.search(r'_lmc-(\d+)\.json$', f).group(1)) / 10.0       # -> 1e11 Msun
    grid[(s['preset'], float(s['M_MW_fixed_1e11']), lmc)] = corrected(f[:-5] + '.npz')

MW = [2, 3, 4, 6, 10]; LMC = [0.5, 1.0, 1.5, 2.0, 2.5]
xe = np.array([1.5, 2.5, 3.5, 5, 8, 12]); ye = np.array([0.25, 0.75, 1.25, 1.75, 2.25, 2.75])
fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.3), sharey=True, layout='constrained')
for ax, preset, title in zip(axes, ('sawala', 'wu'), ('S25 proper motions', 'W26 proper motions')):
    Z = np.full((len(LMC), len(MW)), np.nan)
    for i, l in enumerate(LMC):
        for j, mw in enumerate(MW):
            v = grid.get((preset, float(mw), l))
            if v: Z[i, j] = v[0]
    im = ax.pcolormesh(xe, ye, Z, cmap='inferno', vmin=0, vmax=1, shading='flat')
    for i, l in enumerate(LMC):
        for j, mw in enumerate(MW):
            if np.isfinite(Z[i, j]):
                ax.text((xe[j] + xe[j+1]) / 2, l, f'{Z[i,j]:.2f}', ha='center', va='center', fontsize=6.5,
                        color='white' if Z[i, j] < 0.55 else 'black')
    # published LMC masses from streams: Erkal+19 1.38 (+0.27/-0.24); Vasiliev+21 1.3+/-0.3; Shipp+21 1.4-1.9
    ax.axhspan(1.14, 1.65, color='cyan', alpha=0.15, lw=0)
    ax.axhline(1.38, color='cyan', lw=1, ls='--')
    # LMC heavier than MW
    mwx = np.linspace(1.5, 12, 50); ax.plot(mwx, mwx, color='w', lw=0.8, ls=':')
    ax.set_xlim(1.5, 12); ax.set_ylim(0.25, 2.75); ax.set_xticks(MW)
    ax.set_title(title, fontsize=9); ax.set_xlabel(r'$M_{200}^{\rm MW}$ [$10^{11}\,M_\odot$]')
axes[0].set_ylabel(r'$M_{\rm LMC}$ [$10^{11}\,M_\odot$]')
fig.colorbar(im, ax=axes, label=r'$P_{\rm merge}$ (10 Gyr)', shrink=0.9)
for ext in ('pdf', 'png'):
    fig.savefig(os.path.join(HERE, 'figures', f'fig4_mw_lmc_plane.{ext}'), dpi=200)

for preset in ('sawala', 'wu'):
    print(f"\n{preset.upper()}  P_merge corrected [spurious frac] {{LMC merged <5 Gyr}}")
    print('M_LMC\\M_MW ' + ''.join(f'{mw:>22}' for mw in MW))
    for l in LMC:
        print(f'{l:9.1f}  ' + ''.join(
            (lambda v: f'{v[0]:.3f} [{v[1]:.3f}] {{{v[2]:.2f}}}' if v else ' -')(grid.get((preset, float(mw), l))).rjust(22) for mw in MW))
json.dump({f'{k[0]}|{k[1]}|{k[2]}': v for k, v in grid.items()}, open(os.path.join(LD, 'lmc_grid_summary.json'), 'w'), indent=1)
