"""Round 6 (2026-11-29): why the M31 and M33 proper motions interact at low MW mass (paper Sect. 4, Table 5).

No orbit integration. For saved runs at M_MW = 2 and 10 e11 this regenerates the initial conditions (same seeds,
same inputs, so sample-by-sample identical to the runs; checked against the saved per-sample masses) and computes,
for each sample, the MW's transverse velocity relative to M31 alone and relative to the M31+M33 barycentre, and the
distance of closest approach of the MW to that barycentre on a straight line (b = r v_t / v). It then reads the
remnant-tracked merger outcome within 10 Gyr from the run's .npz and reports medians and the merger probability in
bins of the barycentric transverse velocity.
"""
import os, sys, json, contextlib, io
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE) if os.path.isdir(os.path.join(os.path.dirname(HERE), 'model')) else HERE
sys.path.insert(0, os.path.join(ROOT, 'model')); sys.path.insert(0, ROOT)
os.chdir(ROOT)
import numpy as np
import run_model as rm

DT = 0.001
W31 = dict(pm_ra_cosdec_M31_mean=45.9, pm_ra_cosdec_M31_sigma=8.1, pm_dec_M31_mean=-20.5, pm_dec_M31_sigma=6.6)
W33 = dict(pm_ra_cosdec_M33_mean=30.6, pm_ra_cosdec_M33_sigma=5.7, pm_dec_M33_mean=19.0, pm_dec_M33_sigma=5.7)
G4 = 'MW-M31-M33-LMC_N2500'
# label: (preset, extra overrides, M_MW [1e11], npz holding the tracked 10-Gyr outcome)
RUNS = {}
for mw in (2, 10):
    RUNS[f'S25 inputs, mw{mw}'] = ('sawala', {}, mw, f'results/round2/t20/sawala_{G4}_mw{mw}_t20.npz')
    RUNS[f'S25 + W26 M31 PM, mw{mw}'] = ('sawala', W31, mw, f'results/round2/decomp/sawala_{G4}_mw{mw}_onlyM31PM.npz')
    RUNS[f'S25 + W26 M33 PM, mw{mw}'] = ('sawala', W33, mw, f'results/round2/decomp/sawala_{G4}_mw{mw}_onlyM33PM.npz')
    RUNS[f'S25 + W26 M31+M33 PM, mw{mw}'] = ('sawala', {**W31, **W33}, mw,
                                             f'results/round3/decomp/sawala_{G4}_mw{mw}_M31PM+M33PM.npz')
    RUNS[f'W26 inputs, mw{mw}'] = ('wu', {}, mw, f'results/round2/t20/wu_{G4}_mw{mw}_t20.npz')
# W26 inputs at M_MW = 2e11 with different M33 masses (Sect. 3.5 sensitivity test)
for tag, m, s, path in [('1.0', 10, 3.333, f'results/round2/m33/wu_{G4}_mw2_m33-10.npz'),
                        ('2.0', 20, 6.667, f'results/round3/m33/wu_{G4}_mw2_m33-20.npz'),
                        ('4.3', 43, 10.0, f'results/round3/m33/wu_{G4}_mw2_m33-43.npz')]:
    RUNS[f'W26 inputs, M33 = {tag}, mw2'] = ('wu', dict(m_M33_mean=m, m_M33_sigma=s), 2, path)
    RUNS[f'S25 inputs, M33 = {tag}, mw2'] = ('sawala', dict(m_M33_mean=m, m_M33_sigma=s), 2,
                                            path.replace('/wu_', '/sawala_'))


def merged10(npz):
    d = np.load(npz)
    i = d['idx_merger_M31_MW_tracked'] if 'idx_merger_M31_MW_tracked' in d else d['idx_merger_M31_MW']
    return (i > 0) & (i * DT < 10.0 - 1e-9), d['sample_masses']


rm._set_globals(20, 20)
out = {}
for label, (preset, extra, mw, npz) in RUNS.items():
    if not os.path.exists(npz):
        print('missing', npz); continue
    ov = dict(rm.PRESETS[preset]); ov.update(m_MW_mean=10.0 * mw, m_MW_sigma=1e-6); ov.update(extra)
    p, _ = rm.build_parameters(ov)
    with contextlib.redirect_stdout(io.StringIO()):
        ics = rm.create_ics_fast(['MW', 'M31', 'M33', 'LMC'], p, 2.0, 2500)
    pos = np.array(ics['positions'], dtype=float); vel = np.array(ics['velocities'], dtype=float)
    mass = np.array([list(m) for m in ics['masses']], dtype=float)
    merged, saved_m = merged10(npz)
    assert np.allclose(mass, saved_m), label            # same samples as the saved run
    # CreateICs orders the bodies MW, M31, LMC, M33 (checked: index 2 has the LMC mass, index 3 the M33 mass)
    m31, m33 = mass[:, 1:2], mass[:, 3:4]
    xb = (m31 * pos[:, 1] + m33 * pos[:, 3]) / (m31 + m33)   # M31+M33 barycentre
    vb = (m31 * vel[:, 1] + m33 * vel[:, 3]) / (m31 + m33)

    def vt_b(x, v):
        r = x - pos[:, 0]; w = v - vel[:, 0]
        d = np.linalg.norm(r, axis=1); vr = np.sum(r * w, axis=1) / d
        vt = np.sqrt(np.maximum(np.sum(w * w, axis=1) - vr ** 2, 0))
        return vt, d * vt / np.linalg.norm(w, axis=1)
    vt31, _ = vt_b(pos[:, 1], vel[:, 1])
    vtb, bb = vt_b(xb, vb)
    edges = [0, 25, 50, 75, 1e9]
    bins = {}
    for lo, hi in zip(edges[:-1], edges[1:]):
        s = (vtb >= lo) & (vtb < hi)
        bins[f'{lo:g}-{hi:g}'] = dict(frac=float(s.mean()), P10=float(merged[s].mean()) if s.any() else None)
    out[label] = dict(P10=float(merged.mean()), median_vt_M31=float(np.median(vt31)),
                      median_vt_bary=float(np.median(vtb)), median_b_bary_kpc=float(np.median(bb)),
                      frac_vt_bary_lt_25=float((vtb < 25).mean()), P10_by_vt_bary=bins)
    print(f'{label:34s} P10={merged.mean():.3f}  vt(M31)={np.median(vt31):5.1f}  vt(bary)={np.median(vtb):5.1f}'
          f'  b={np.median(bb):5.0f} kpc  ' + '  '.join(f"{k}:{v['frac']:.2f}/{v['P10'] if v['P10'] is None else round(v['P10'], 2)}"
                                                for k, v in bins.items()))
os.makedirs('results/round6', exist_ok=True)
json.dump(out, open('results/round6/m33_interaction.json', 'w'), indent=1)

# How much of a change in P is due to the shift of the barycentric v_t distribution alone: re-weight the
# per-bin merger probabilities of run A with the bin fractions of run B ("A conditional, B distribution").
def reweight(a, b):
    A, B = out[a]['P10_by_vt_bary'], out[b]['P10_by_vt_bary']
    p = sum(B[k]['frac'] * A[k]['P10'] for k in A if A[k]['P10'] is not None)
    return dict(P_A=out[a]['P10'], P_B=out[b]['P10'], P_A_cond_B_dist=p,
                fraction_of_change_from_vt_shift=(out[a]['P10'] - p) / (out[a]['P10'] - out[b]['P10']))
out['reweighting'] = {
    'W26 M31 PM: S25 -> W26 M33 PM (mw2)': reweight('S25 + W26 M31 PM, mw2', 'S25 + W26 M31+M33 PM, mw2'),
    'W26 inputs: M33 1.0 -> 4.3 (mw2)': reweight('W26 inputs, M33 = 1.0, mw2', 'W26 inputs, M33 = 4.3, mw2')}
for k, v in out['reweighting'].items():
    print(k, {kk: round(vv, 3) for kk, vv in v.items()})
json.dump(out, open('results/round6/m33_interaction.json', 'w'), indent=1)
