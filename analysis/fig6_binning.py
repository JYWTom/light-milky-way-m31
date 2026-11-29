"""
Check against S25 Fig. 6 (top-left panel).

S25's Fig. 6 is NOT a set of fixed-mass runs: it bins the fiducial Monte Carlo sample (MW mass sampled
1.0 +/- 0.2e12, M31 1.3 +/- 0.4e12, truncated at +/-2 sigma) on a 7x7 grid of (M_M31, M_MW) and shows
the merger fraction in each cell, all other observables marginalised.

We rebuild that panel from our own fiducial N = 50,000 run (which saved per-sample masses) and compare:
  (a) cell by cell with the S25 panel (read by eye from the published figure), and
  (b) the M_MW-binned, M31-marginalised probability with our fixed-M_MW grid (Fig. 1).
Because every input is drawn independently, (b) should agree within the binomial errors.

Usage: python analysis/fig6_binning.py   (reads results/, prints tables, writes results/fig6_binning.json)
"""
import os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # repository root
sys.path.insert(0, os.path.join(ROOT, 'model'))
os.chdir(ROOT)                                                       # paths below are relative to the root
import json, os
import numpy as np

HERE = ROOT
R = os.path.join(HERE, 'results')

d = np.load(os.path.join(R, 'sawala_MW-M31-M33-LMC_N50000.npz'), allow_pickle=True)
m = d['sample_masses']            # (N, 4) in 1e10 Msun; galaxy order MW, M31, M33, LMC (checked below)
merged = d['idx_merger_M31_MW'] > 0
mw, m31 = m[:, 0] / 100., m[:, 1] / 100.   # -> 1e12 Msun
print(f"N = {len(mw)}, P_merge = {merged.mean():.4f}")
print(f"M_MW range {mw.min():.3f}-{mw.max():.3f}, M31 range {m31.min():.3f}-{m31.max():.3f} (1e12 Msun)")

# column-order check on a fixed-MW grid file: the MW column must be constant
g = np.load(os.path.join(R, 'grid', 'sawala_MW-M31-M33-LMC_N2500_mw6.npz'), allow_pickle=True)['sample_masses']
assert np.allclose(g[:, 0], 60.0), 'column 0 is not the MW mass'

# 7x7 grid spanning +/-2 sigma, as in S25 Fig. 6 (axes 0.6-1.4 and 0.5-2.1)
mw_edges = np.linspace(0.6, 1.4, 8)
m31_edges = np.linspace(0.5, 2.1, 8)
P = np.full((7, 7), np.nan); N = np.zeros((7, 7), int)
for i in range(7):
    for j in range(7):
        sel = (mw >= mw_edges[i]) & (mw < mw_edges[i+1]) & (m31 >= m31_edges[j]) & (m31 < m31_edges[j+1])
        N[i, j] = sel.sum()
        if sel.sum():
            P[i, j] = merged[sel].mean()

print("\nS25 Fig. 6 top-left panel, rebuilt (rows: M_MW bin, columns: M31 bin; 1e12 Msun)")
print("M_MW \\ M31 " + " ".join(f"{0.5*(a+b):6.2f}" for a, b in zip(m31_edges[:-1], m31_edges[1:])))
for i in range(6, -1, -1):
    print(f"{mw_edges[i]:.2f}-{mw_edges[i+1]:.2f}  " + " ".join(f"{p:6.2f}" for p in P[i]))
print("cell counts:")
for i in range(6, -1, -1):
    print(f"{mw_edges[i]:.2f}-{mw_edges[i+1]:.2f}  " + " ".join(f"{n:6d}" for n in N[i]))
print(f"range over cells: {np.nanmin(P):.2f}-{np.nanmax(P):.2f} (S25 colour-bar markers: ~0.17 and ~0.80)")

# M_MW-binned, M31-marginalised, vs fixed-mass grid
print("\nP(merge | M_MW bin), M31 marginalised, vs fixed-M_MW grid (Fig. 1, N=2500)")
narrow = 0.05
rows = []
for mc in [0.6, 0.8, 1.0, 1.2, 1.4]:
    sel = np.abs(mw - mc) < narrow
    p = merged[sel].mean(); e = np.sqrt(p * (1 - p) / sel.sum())
    gj = json.load(open(os.path.join(R, 'grid', f'sawala_MW-M31-M33-LMC_N2500_mw{mc*10:g}.json')))
    rows.append(dict(M_MW=mc, n_bin=int(sel.sum()), P_bin=p, err_bin=e,
                     P_fixed=gj['P_merge'], err_fixed=gj['P_merge_binom_err']))
    print(f"M_MW = {mc:.1f}e12 (|dM|<{narrow}): binned {p:.3f}+/-{e:.3f} (n={sel.sum()}), "
          f"fixed {gj['P_merge']:.3f}+/-{gj['P_merge_binom_err']:.3f}")

# what the lowest-MW row looks like as a function of M31
i = 0
print(f"\nLowest MW row ({mw_edges[0]:.2f}-{mw_edges[1]:.2f}e12): P by M31 bin =",
      np.round(P[i], 2), " counts =", N[i])
low = (mw < mw_edges[1])
print(f"  marginalised over M31: {merged[low].mean():.3f} (n={low.sum()})")

json.dump(dict(mw_edges=mw_edges.tolist(), m31_edges=m31_edges.tolist(), P=np.nan_to_num(P, nan=-1).tolist(),
               N=N.tolist(), marginal=rows,
               lowest_row_marginal=float(merged[low].mean()), lowest_row_n=int(low.sum())),
          open(os.path.join(R, 'fig6_binning.json'), 'w'), indent=1)
