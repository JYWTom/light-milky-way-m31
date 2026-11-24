"""Figure 3: P_merge on the (M_MW, M_M31) plane, with Local Group mass constraints overlaid (experiment E3)."""
import glob, json, os, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42   # embed TrueType, not Type 3 (journal requirement)
matplotlib.rcParams['ps.fonttype'] = 42
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
TD = os.path.join(HERE, 'results', 'timing')
ta = json.load(open(os.path.join(TD, 'ta_masses.json')))
SAT = 0.45   # M33 (0.3) + LMC (0.15) fiducial halo masses, 1e12 Msun

def corrected(npz):
    d = np.load(npz)
    mm = d['idx_merger_M31_MW'] > 0
    spur = mm & (d['t_m_M31_MW'] == d['t_m_LMC_MW']) & (d['sample_masses'][:, 2] > d['sample_masses'][:, 0])
    return (mm & ~spur).mean()

grid = {}
for f in glob.glob(os.path.join(TD, '*_m31-*.json')):
    s = json.load(open(f))
    m31 = int(re.search(r'_m31-(\d+)\.json$', f).group(1)) / 100.0
    grid[(s['preset'], s['M_MW_fixed_1e11'], m31)] = corrected(f[:-5] + '.npz')

MW = [2, 4, 6, 10]; M31 = [1.0, 1.5, 2.0, 2.5, 3.0, 3.5]
fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.6), sharey=True, layout='constrained')
for ax, preset, title in zip(axes, ('sawala', 'wu'), ('S25 proper motions', 'W26 proper motions')):
    Z = np.full((len(M31), len(MW)), np.nan)
    for i, m31 in enumerate(M31):
        for j, mw in enumerate(MW):
            Z[i, j] = grid.get((preset, mw, m31), np.nan)
    xe = np.array([1, 3, 5, 8, 12]); ye = np.array([0.75, 1.25, 1.75, 2.25, 2.75, 3.25, 3.75])
    im = ax.pcolormesh(xe, ye, Z, cmap='inferno', vmin=0, vmax=1, shading='flat')
    for i, m31 in enumerate(M31):
        for j, mw in enumerate(MW):
            if np.isfinite(Z[i, j]):
                ax.text((xe[j] + xe[j+1]) / 2, m31, f'{Z[i,j]:.2f}', ha='center', va='center', fontsize=6.5,
                        color='white' if Z[i, j] < 0.55 else 'black')
    mwx = np.linspace(1, 12, 50)
    # LG mass = sum of parts: Sawala, Teeriaho & Johansson (2023): 3.2 (+1.2/-0.9) e12
    for M_LG, ls, lab in ((3.2, '-', r'$M_{\rm LG}=3.2$ (STJ23)'), (2.3, ':', None), (4.4, ':', None)):
        ax.plot(mwx, M_LG - SAT - mwx / 10, color='cyan', ls=ls, lw=1.2, label=lab)
    # classical timing mass for this PM solution (this work)
    mta = ta[preset]['M_TA_1e12'][1]
    ax.plot(mwx, mta - SAT - mwx / 10, color='lime', ls='--', lw=1.2, label=rf'$M_{{\rm TA}}={mta:.1f}$ (this work)')
    ax.axhspan(0.7, 2.3, color='white', alpha=0.0)
    ax.axhline(2.3, color='w', lw=0.6, ls='-.'); ax.text(11.8, 2.33, r'max indep. $M_{\rm M31}$', ha='right', va='bottom', fontsize=6, color='w')
    ax.set_xlim(1, 12); ax.set_ylim(0.75, 3.75)
    ax.set_xticks(MW); ax.set_title(title, fontsize=9)
    ax.set_xlabel(r'$M_{200}^{\rm MW}$ [$10^{11}\,M_\odot$]')
    pass
axes[0].set_ylabel(r'$M_{200}^{\rm M31}$ [$10^{12}\,M_\odot$]')
fig.colorbar(im, ax=axes, label=r'$P_{\rm merge}$ (10 Gyr)', shrink=0.9); h, l = axes[1].get_legend_handles_labels(); h0, l0 = axes[0].get_legend_handles_labels(); fig.legend(h0[:1] + [h0[-1], h[-1]], [l0[0], 'M_TA S25 (this work)'.replace('M_TA', r'$M_{\rm TA}=5.2$'), 'M_TA W26 (this work)'.replace('M_TA', r'$M_{\rm TA}=4.6$')], loc='outside lower center', ncol=3, fontsize=7, frameon=False)
for ext in ('pdf', 'png'):
    fig.savefig(os.path.join(HERE, 'figures', f'fig3_timing_plane.{ext}'), dpi=200)

# P along the LG-mass constraint: interpolate in M31 at each M_MW
print("P_merge along M_MW + M_M31 + 0.45 = M_LG (linear interpolation in M31)")
for preset in ('sawala', 'wu'):
    for M_LG in (2.3, 3.2, 4.4, ta[preset]['M_TA_1e12'][1]):
        row = []
        for mw in MW:
            m31 = M_LG - SAT - mw / 10
            ys = [grid.get((preset, mw, x), np.nan) for x in M31]
            row.append(np.interp(m31, M31, ys, left=np.nan, right=np.nan))
        print(f"  {preset:6s} M_LG={M_LG:4.2f}: " + '  '.join(f"MW={mw}: M31={M_LG-SAT-mw/10:.2f} P={p:.2f}" for mw, p in zip(MW, row)))
json.dump({f'{k[0]}|{k[1]}|{k[2]}': v for k, v in grid.items()}, open(os.path.join(TD, 'timing_grid_summary.json'), 'w'), indent=1)
