"""Experiment E4: robustness of P_merge(M_MW) to model choices. Prints a table and makes Figure 2."""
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
import tracked as tk

HERE = ROOT
RD = os.path.join(HERE, 'results', 'robust')
VARIANTS = [('base', 'baseline (prop. DF, 20/20 kpc)'), ('dfhier', 'DF hierarchical'), ('dfnone', 'no DF'),
            ('merge10', 'merger 10 kpc'), ('merge30', 'merger 30 kpc'), ('soft10', 'softening 10 kpc'),
            ('soft30', 'softening 30 kpc'), ('lmc1', r'$M_{\rm LMC}=1.0\times10^{11}$'),
            ('lmc2', r'$M_{\rm LMC}=2.0\times10^{11}$'), ('noclip', 'no 2$\\sigma$ clipping'),
            ('cDJ19', r'$c_{\rm MW}$ from $c$–$M$ relation')]
MASSES = [2, 4, 5, 6, 10]

R2 = os.path.join(HERE, 'results', 'round2', 'robust')

def cell(npz):
    """Round 2: remnant-tracked P (tracked.py) where a tracked re-run exists (M_MW = 2, 4), raw P otherwise
    (exact at M_MW >= 5); plus the fraction of samples with an LMC-MW merger before 5 Gyr."""
    d = np.load(npz)
    lmc_early = (d['idx_merger_LMC_MW'] > 0) & (d['t_m_LMC_MW'] < 5)
    return tk.p_merge(npz), float(lmc_early.mean())

res = {}
for f in glob.glob(os.path.join(RD, '*_N*.json')):
    s = json.load(open(f))
    tag = re.search(r'_mw[\d.]+_(\w+)\.json$', f).group(1)
    f2 = os.path.join(R2, os.path.basename(f))
    use = f2 if os.path.exists(f2) else f
    pc, le = cell(use[:-5] + '.npz')
    res[(s['preset'], tag, s['M_MW_fixed_1e11'])] = dict(P_raw=s['P_merge'], Pc=pc, err=tk.binom(pc, s['N_s']),
                                                          lmc_early=le, tracked=tk.has_tracking(use[:-5] + '.npz'))
# c-M variant (Diemer & Joyce 2019 concentrations; cm_grid.sh, N = 2500), tracked re-runs at M_MW = 2, 4
for f in glob.glob(os.path.join(HERE, 'results', 'cm', '*_cDJ19.json')):
    s = json.load(open(f))
    f2 = os.path.join(HERE, 'results', 'round2', 'cm', os.path.basename(f))
    use = f2 if os.path.exists(f2) else f
    pc, le = cell(use[:-5] + '.npz')
    res[(s['preset'], 'cDJ19', s['M_MW_fixed_1e11'])] = dict(P_raw=s['P_merge'], Pc=pc, err=tk.binom(pc, s['N_s']),
                                                             lmc_early=le, tracked=tk.has_tracking(use[:-5] + '.npz'))

for preset in ('sawala', 'wu'):
    print(f"\n{preset.upper()}  P_merge (remnant-tracked at M_MW = 2, 4; raw otherwise)  [fraction with LMC-MW merger < 5 Gyr]")
    print(f"{'variant':10s}" + ''.join(f"{'M='+str(m):>16s}" for m in MASSES))
    for tag, _ in VARIANTS:
        cells = []
        for m in MASSES:
            r = res.get((preset, tag, m))
            cells.append(f"{r['Pc']:.3f} [{r['lmc_early']:.2f}]" if r else '        -')
        print(f"{tag:10s}" + ''.join(f"{c:>16s}" for c in cells))

fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.5), sharey=True, layout='constrained')
cmap = plt.get_cmap('tab10')
for ax, preset, title in zip(axes, ('sawala', 'wu'), ('S25 proper motions', 'W26 proper motions')):
    ax.axvspan(2, 6, color='0.93', zorder=0)
    for i, (tag, lab) in enumerate(VARIANTS):
        pts = [(m, res[(preset, tag, m)]['Pc']) for m in MASSES if (preset, tag, m) in res]
        if not pts:
            continue
        m, p = np.array(pts).T
        err = [res[(preset, tag, mm)]['err'] for mm in m]
        kw = dict(color='k', lw=2, zorder=5) if tag == 'base' else dict(color=cmap(i % 10), lw=1, alpha=0.85)
        if tag == 'cDJ19':
            kw['ls'] = '--'
        ax.errorbar(m, p, yerr=err, marker='o', ms=3, capsize=1.5, elinewidth=0.8, label=lab, **kw)
    ax.set_title(title, fontsize=9)
    ax.set_xlabel(r'$M_{200}^{\rm MW}$ [$10^{11}\,M_\odot$]')
    ax.set_ylim(0, 1)
axes[0].set_ylabel(r'$P_{\rm merge}$ (10 Gyr)')
h, l = axes[1].get_legend_handles_labels(); fig.legend(h, l, fontsize=6.5, loc='outside lower center', frameon=False, ncol=4)
os.makedirs(os.path.join(HERE, 'figures'), exist_ok=True)
for ext in ('pdf', 'png'):
    fig.savefig(os.path.join(HERE, 'figures', f'fig2_robustness.{ext}'), dpi=200)
json.dump({f'{k[0]}|{k[1]}|{k[2]}': v for k, v in res.items()}, open(os.path.join(RD, 'robust_summary.json'), 'w'), indent=1)
