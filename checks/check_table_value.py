"""Re-derive one Table 5 value by hand from the raw per-sample output (the author's independent check H2).

It deliberately does NOT import tracked.py or read the JSON summary. It counts the merger records itself, so you can
compare the count with the number printed in the paper.

Default run: the superseded "most defensible" run with the unconverted M33 mass, S25 inputs, M_MW = 2e11, c_MW = 20, M33 = 4.3 +/- 1.0e11, integrated
to 20 Gyr. Table 5 of the paper quotes P_merge within 10 / 20 Gyr = 0.564 / 0.722 for this run (the superseded M33 = 4.3 block).

Usage (from the repository root):
    python checks/check_table_value.py
    python checks/check_table_value.py results/round3/t20/wu_MW-M31-M33-LMC_N2500_mw2_t20_cMW-20_m33-43.npz

What each step means:
  idx_merger_M31_MW_tracked[i] = time step at which the MW and M31 material of sample i first ended up in one body
                                 (0 = never merged within the integration); 1 step = 0.001 Gyr.
  P_merge(<T) = (number of samples with 0 < idx * 0.001 < T) / N.
"""
import os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # repository root
sys.path.insert(0, os.path.join(ROOT, 'model'))
os.chdir(ROOT)                                                       # paths below are relative to the root
import numpy as np

DEFAULT = 'results/round3/t20/sawala_MW-M31-M33-LMC_N2500_mw2_t20_cMW-20_m33-43.npz'
path = sys.argv[1] if len(sys.argv) > 1 else DEFAULT
d = np.load(path)

N = len(d['idx_merger_M31_MW_tracked'])
t_tracked = d['idx_merger_M31_MW_tracked'] * 0.001   # Gyr
t_raw = d['idx_merger_M31_MW'] * 0.001
merged_tr = d['idx_merger_M31_MW_tracked'] > 0
merged_raw = d['idx_merger_M31_MW'] > 0

print(f'file: {path}')
print(f'N samples: {N}')
print('\nSampled masses, mean +/- std per column (units 1e10 Msun). Identify which column is the MW, M31, M33, LMC:')
m = d['sample_masses']
for j in range(m.shape[1]):
    print(f'  column {j}: {m[:, j].mean():8.2f} +/- {m[:, j].std():6.2f}   (min {m[:, j].min():.1f}, max {m[:, j].max():.1f})')

print('\nMW-M31 mergers counted by hand:')
for T in (10, 20):
    k_tr = int((merged_tr & (t_tracked < T - 1e-9)).sum())
    k_raw = int((merged_raw & (t_raw < T - 1e-9)).sum())
    p = k_tr / N
    print(f'  within {T:2d} Gyr: {k_tr:4d} / {N} = {p:.4f}  (binomial 1-sigma {np.sqrt(p * (1 - p) / N):.4f});'
          f'  raw code bookkeeping: {k_raw} / {N} = {k_raw / N:.4f}')

med = np.median(t_tracked[merged_tr & (t_tracked < 10 - 1e-9)])
print(f'\nMedian merger time of the samples that merge within 10 Gyr: {med:.2f} Gyr')
print('Now compare these numbers with the paper (Table 5, Appendix A) and write down what you found.')
