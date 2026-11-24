"""Figure 1 draft: MW-M31 merger probability within 10 Gyr vs fixed Milky Way M200 (experiment E2)."""
import glob, json, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42   # embed TrueType, not Type 3 (journal requirement)
matplotlib.rcParams['ps.fonttype'] = 42
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
rows = [json.load(open(f)) for f in glob.glob(os.path.join(HERE, 'results', 'grid', '*.json'))]

style = {'sawala': dict(label='S25 PMs (Gaia EDR3)', color='#4C72B0', marker='o'),
         'wu':     dict(label='W26 PMs (corrected Gaia)', color='#DD8452', marker='s')}

fig, ax = plt.subplots(figsize=(3.5, 2.9), layout='constrained')
# Keplerian-decline MW mass (Jiao et al. 2023: ~2e11 Msun) and the range no previous merger study tested
ax.axvspan(2, 6, color='0.92', zorder=0)
ax.text(4, 0.97, 'untested by\nS25 / W26', ha='center', va='top', fontsize=7, color='0.35')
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
    ax.errorbar(m, p, yerr=e, color=st['color'], marker=st['marker'], ms=4, lw=1.2, capsize=2, label=st['label'])
    for x in r:
        table.append((preset, x['M_MW_fixed_1e11'], x['P_merge'], x['P_merge_binom_err'], x['median_t_merge_Gyr']))
    # artefact correction: samples where the LMC outweighs the MW and absorbs it are counted by
    # calculate_mergers as MW-M31 mergers (existence of MW -> 0). Remove those and replot as open symbols.
    pc = []
    for x in r:
        d = np.load(os.path.join(HERE, 'results', 'grid', f"{preset}_MW-M31-M33-LMC_N{x['N_s']}_mw{x['M_MW_fixed_1e11']:g}.npz"))
        mm = d['idx_merger_M31_MW'] > 0
        spur = mm & (d['t_m_M31_MW'] == d['t_m_LMC_MW']) & (d['sample_masses'][:, 2] > d['sample_masses'][:, 0])
        pc.append((mm & ~spur).mean())
    pc = np.array(pc); fix = np.abs(pc - p) > 1e-9
    ax.plot(m[fix], pc[fix], ls='none', marker=st['marker'], mfc='white', mec=st['color'], ms=4)

ax.set_xlabel(r'$M_{200}^{\rm MW}$ [$10^{11}\,M_\odot$]')
ax.set_ylabel(r'$P_{\rm merge}$ (10 Gyr)')
ax.set_xlim(1.5, 14.5); ax.set_ylim(0, 1)
ax.legend(fontsize=6, loc='lower right', frameon=False)
os.makedirs(os.path.join(HERE, 'figures'), exist_ok=True)
for ext in ('pdf', 'png'):
    fig.savefig(os.path.join(HERE, 'figures', f'fig1_Pmerge_vs_MMW.{ext}'), dpi=200)

print(f"{'preset':7s} {'M_MW':>5s} {'P':>6s} {'err':>6s} {'t_med':>6s}")
for row in sorted(table):
    print(f"{row[0]:7s} {row[1]:5g} {row[2]:6.3f} {row[3]:6.3f} {row[4] if row[4] is None else round(row[4],2)!s:>6s}")
