"""Tabulate the friction diagnostic (diag_friction.py / diag_grid.sh). Usage: python diag_summary.py"""
import os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # repository root
sys.path.insert(0, os.path.join(ROOT, 'model'))
os.chdir(ROOT)                                                       # paths below are relative to the root
import json, os
import numpy as np

HERE = ROOT
D = os.path.join(HERE, 'results', 'diag')
rows = []
print(f"{'preset':6s} {'MW':>3s} {'M31':>4s} | {'P':>5s} {'P_Fig3':>6s} | {'r_p':>4s} {'v_p':>5s} | "
      f"{'E0':>7s} {'W_p':>7s} | {'bnd0':>4s} {'bndP':>4s} {'Pm|bndP':>7s} {'Pm|unb':>6s} | {'r_p(m)':>6s} {'r_p(nm)':>7s}")
for p in ['sawala', 'wu']:
    for mw in [2, 4, 10]:
        for m31 in [100, 200, 350]:
            name = f"{p}_mw{mw}_m31-{m31}"
            s = json.load(open(os.path.join(D, name + '.json')))
            d = np.load(os.path.join(D, name + '.npz'))
            mg = d['merged'] > 0
            bP = (d['E0'] + d['W_peri']) < 0
            r = dict(preset=p, M_MW=mw / 10, M_M31=m31 / 100, P=float(mg.mean()),
                     P_fig3=s.get('P_merge_timing_grid'),
                     r_peri=float(np.median(d['r_peri'])), v_peri=float(np.median(d['v_peri'])),
                     E0=float(np.median(d['E0'])), W_peri=float(np.median(d['W_peri'])),
                     bound0=float((d['E0'] < 0).mean()), bound_peri=float(bP.mean()),
                     P_given_bound=float(mg[bP].mean()) if bP.any() else None,
                     P_given_unbound=float(mg[~bP].mean()) if (~bP).any() else None,
                     r_peri_merged=float(np.median(d['r_peri'][mg])) if mg.any() else None,
                     r_peri_not=float(np.median(d['r_peri'][~mg])) if (~mg).any() else None,
                     t_peri=float(np.median(d['t_peri'])))
            rows.append(r)
            f = lambda x, fmt: (format(x, fmt) if x is not None else '   -')
            print(f"{p:6s} {mw/10:3.1f} {m31/100:4.1f} | {r['P']:5.3f} {f(r['P_fig3'], '6.3f')} | {r['r_peri']:4.0f} "
                  f"{r['v_peri']:5.0f} | {r['E0']:7.0f} {r['W_peri']:7.0f} | {r['bound0']:4.2f} {r['bound_peri']:4.2f} "
                  f"{f(r['P_given_bound'], '7.2f')} {f(r['P_given_unbound'], '6.2f')} | {f(r['r_peri_merged'], '6.0f')} "
                  f"{f(r['r_peri_not'], '7.0f')}")
json.dump(rows, open(os.path.join(HERE, 'results', 'diag_summary.json'), 'w'), indent=1)
