"""Figure 1 draft: MW-M31 merger probability within 10 Gyr vs fixed Milky Way M200 (experiment E2)."""
import os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # repository root
sys.path.insert(0, os.path.join(ROOT, 'model'))
os.chdir(ROOT)                                                       # paths below are relative to the root
import glob, json, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42   # embed TrueType, not Type 3 (journal requirement)
matplotlib.rcParams['ps.fonttype'] = 42
import matplotlib.pyplot as plt
import tracked as tk

HERE = ROOT
rows = [json.load(open(f)) for f in glob.glob(os.path.join(HERE, 'results', 'grid', '*.json'))]

style = {'sawala': dict(label='S25 PMs (Gaia EDR3)', color='#4C72B0', marker='o'),
         'wu':     dict(label='W26 PMs (corrected Gaia)', color='#DD8452', marker='s')}

fig, ax = plt.subplots(figsize=(3.5, 2.9), layout='constrained')
# Keplerian-decline MW mass (Jiao et al. 2023: ~2e11 Msun) and the range no previous merger study tested
ax.axvspan(2, 6, color='0.92', zorder=0)
ax.text(4.0, 0.10, 'untested by\nS25 / W26', ha='center', va='bottom', fontsize=7, color='0.35')
ax.axvline(2.06, color='0.5', ls=':', lw=1)
ax.text(2.15, 0.03, 'Jiao+23', fontsize=7, color='0.4', va='bottom')

table = []
for preset, st in style.items():
    r = sorted([x for x in rows if x['preset'] == preset], key=lambda x: x['M_MW_fixed_1e11'])
    if not r:
        continue
    m = np.array([x['M_MW_fixed_1e11'] for x in r])
    p = np.array([x['P_merge'] for x in r])
    e = np.array([x['P_merge_binom_err'] for x in r])
    for x in r:
        table.append((preset, x['M_MW_fixed_1e11'], x['P_merge'], x['P_merge_binom_err'], x['median_t_merge_Gyr']))
    # Round 2: remnant-tracked P (tracked.py) from the 20-Gyr re-runs, whose first 10 Gyr are identical to the grid
    # runs (checked); these replace the raw values at M_MW <= 4, where M33 (and, in principle, the LMC) can absorb the MW.
    # The same runs give P within 20 Gyr (dashed, open symbols).
    m20, p20, e20 = [], [], []
    for k, x in enumerate(r):
        f20 = os.path.join(HERE, 'results', 'round2', 't20', f"{preset}_MW-M31-M33-LMC_N{x['N_s']}_mw{x['M_MW_fixed_1e11']:g}_t20.npz")
        if os.path.exists(f20):
            ptr = tk.p_merge(f20, 10.0)
            table.append((preset + '_tracked', x['M_MW_fixed_1e11'], ptr, tk.binom(ptr, x['N_s']), None))
            p[k] = ptr
            q = tk.p_merge(f20, 20.0); m20.append(x['M_MW_fixed_1e11']); p20.append(q); e20.append(tk.binom(q, x['N_s']))
            table.append((preset + '_20Gyr', x['M_MW_fixed_1e11'], q, tk.binom(q, x['N_s']), None))
    ax.errorbar(m, p, yerr=e, color=st['color'], marker=st['marker'], ms=4, lw=1.2, capsize=2,
                label=st['label'].split(' (')[0] + ', 10 Gyr')
    if m20:
        ax.errorbar(m20, p20, yerr=e20, color=st['color'], marker=st['marker'], mfc='white', ms=4, lw=1, ls='--',
                    capsize=2, label=st['label'].split(' (')[0] + ', 20 Gyr')

ax.set_xlabel(r'$M_{200}^{\rm MW}$ [$10^{11}\,M_\odot$]')
ax.set_ylabel(r'$P_{\rm merge}$')
ax.set_xlim(1.5, 14.5); ax.set_ylim(0, 1)
ax.legend(fontsize=6, loc='lower right', frameon=False)
os.makedirs(os.path.join(HERE, 'figures'), exist_ok=True)
for ext in ('pdf', 'png'):
    fig.savefig(os.path.join(HERE, 'figures', f'fig1_Pmerge_vs_MMW.{ext}'), dpi=200)

print(f"{'preset':7s} {'M_MW':>5s} {'P':>6s} {'err':>6s} {'t_med':>6s}")
for row in sorted(table):
    print(f"{row[0]:7s} {row[1]:5g} {row[2]:6.3f} {row[3]:6.3f} {row[4] if row[4] is None else round(row[4],2)!s:>6s}")
