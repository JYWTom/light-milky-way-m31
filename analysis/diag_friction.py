"""
Diagnostic: why does a heavier M31 not restore the merger when the MW is light?

For fixed (M_MW, M_M31) we integrate the same Monte Carlo samples as the timing grid (same seeds, N, chunking
does not matter) and record, for the MW--M31 pair:
  r_p, v_p       distance and relative speed at the first pericentre (first local minimum of the separation)
  E0             initial relative orbital energy (point masses, softened; can be > 0 for a light pair) per unit reduced mass, 0.5 v^2 - G (M_MW+M_M31)/sqrt(r^2+eps^2)
  W_p, W_tot     work done by dynamical friction on the relative orbit (per unit reduced mass) up to the first
                 pericentre, and up to the merger or 10 Gyr
  in_r200        whether the MW enters M31's r200 (or vice versa) before the first pericentre
  merged         MW--M31 merger flag from the original calculate_mergers (must match the timing grid)

The physics is untouched: we wrap sc.getDynamicalFriction_proportional so that it returns exactly what the
original returns, and only *reads* positions, velocities, masses and the friction it computed.
In the code's units, accelerations are (km/s)^2/kpc and velocities change by acc*dt, so sum(a_rel.v_rel*dt) is
the change in 0.5 v_rel^2 due to friction, directly comparable with E0.

Usage: python diag_friction.py --preset sawala --mw 2 --m31 100 --N 1000
"""
import os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # repository root
sys.path.insert(0, os.path.join(ROOT, 'model'))
os.chdir(ROOT)                                                       # paths below are relative to the root
import argparse, json, os, time
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np
from multiprocessing import Pool
import run_model as rm
sc = rm.sc

_orig = sc.getDynamicalFriction_proportional
REC = {}

def _reset():
    REC.update(r=[], v=[], P=[], alive=True, rho=[], host_r200=None, inside=[])

def _wrapped(pos, mass, vel, concentrations, r_s, r_200, vmax):
    fric = _orig(pos, mass, vel, concentrations, r_s, r_200, vmax)
    if REC['alive'] and mass[0] > 0 and mass[1] > 0:
        dr = pos[1] - pos[0]; dv = vel[1] - vel[0]
        a_rel = fric[1] - fric[0]
        REC['r'].append(np.linalg.norm(dr)); REC['v'].append(np.linalg.norm(dv))
        REC['P'].append(float(a_rel @ dv))
        host = 1 if mass[1] > mass[0] else 0
        REC['inside'].append(np.linalg.norm(dr) < r_200[host])
    else:
        REC['alive'] = False
    return fric

sc.getDynamicalFriction_proportional = _wrapped

def _work(args):
    chunk, galaxies, df, soft, thresh = args
    rm._set_globals(soft, thresh)
    out = []
    n = len(chunk['masses'])
    for s in range(n):
        one = {k: v[s:s+1] for k, v in chunk.items()}
        _reset()
        orbits, vels, existence = sc.IntegrateOrbits(one, df)
        res = sc.calculate_mergers(galaxies, orbits, existence, 1)
        merged = bool(np.asarray(res[2])[0] > 0)
        t_m = float(np.asarray(res[1])[0])
        r = np.array(REC['r']); v = np.array(REC['v']); P = np.array(REC['P']); ins = np.array(REC['inside'])
        # first pericentre: running minimum of the separation until it has grown again by > 30 kpc
        # (ignores small wiggles caused by the LMC/M33 tugging on the MW); last point if it merges first
        k, rmin = len(r) - 1, np.inf
        for i in range(len(r)):
            if r[i] < rmin:
                rmin, k = r[i], i
            elif r[i] > rmin + 30.:
                break
        m = np.array(one['masses'][0], dtype=float)
        p0 = np.array(one['positions'][0], dtype=float); v0 = np.array(one['velocities'][0], dtype=float)
        r0 = np.linalg.norm(p0[1] - p0[0]); u0 = np.linalg.norm(v0[1] - v0[0])
        E0 = 0.5 * u0**2 - sc.G * (m[0] + m[1]) / np.sqrt(r0**2 + sc.softening**2)
        out.append([merged, t_m, r[k], v[k], k * sc.dt, P[:k+1].sum() * sc.dt, P.sum() * sc.dt, E0,
                    bool(ins[:k+1].any()), float(ins[:k+1].sum() * sc.dt), m[0], m[1], m[3] if len(m) > 3 else np.nan])
    return out

KEYS = ['merged', 't_merge', 'r_peri', 'v_peri', 't_peri', 'W_peri', 'W_tot', 'E0', 'in_r200_before_peri',
        't_in_r200_before_peri', 'M_MW', 'M_M31', 'M_LMC']

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--preset', default='sawala', choices=list(rm.PRESETS))
    ap.add_argument('--mw', type=float, required=True, help='1e11 Msun')
    ap.add_argument('--m31', type=float, required=True, help='code units, 1e10 Msun')
    ap.add_argument('--N', type=int, default=1000)
    ap.add_argument('--chunk', type=int, default=5)
    ap.add_argument('--nproc', type=int, default=None)
    ap.add_argument('--outdir', default='results/diag')
    a = ap.parse_args()
    galaxies = ['MW', 'M31', 'M33', 'LMC']
    ov = dict(rm.PRESETS[a.preset]); ov.update(m_MW_mean=10.0 * a.mw, m_MW_sigma=1e-6,
                                               m_M31_mean=a.m31, m_M31_sigma=1e-6)
    t0 = time.time()
    rm._set_globals(20, 20)
    params, _ = rm.build_parameters(ov)
    import contextlib, io
    with contextlib.redirect_stdout(io.StringIO()):
        ICs = rm.create_ics_fast(galaxies, params, 2.0, a.N)
    chunks = [({k: v[i:i+a.chunk] for k, v in ICs.items()}, galaxies, 'proportional', 20, 20)
              for i in range(0, a.N, a.chunk)]
    os.environ.setdefault('TQDM_DISABLE', '1')
    with Pool(a.nproc or os.cpu_count()) as pool:
        parts = pool.map(_work, chunks)
    arr = np.array([row for p in parts for row in p], dtype=float)
    os.makedirs(a.outdir, exist_ok=True)
    name = f"{a.preset}_mw{a.mw:g}_m31-{a.m31:g}"
    np.savez(os.path.join(a.outdir, name + '.npz'), **{k: arr[:, i] for i, k in enumerate(KEYS)})
    d = {k: arr[:, i] for i, k in enumerate(KEYS)}
    s = dict(preset=a.preset, M_MW_1e11=a.mw, M_M31_1e10=a.m31, N=a.N, P_merge=float(d['merged'].mean()),
             median_r_peri=float(np.median(d['r_peri'])), median_v_peri=float(np.median(d['v_peri'])),
             median_E0=float(np.median(d['E0'])),
             median_W_peri=float(np.median(d['W_peri'])), median_W_tot=float(np.median(d['W_tot'])),
             frac_bound_initially=float((d['E0'] < 0).mean()),
             frac_bound_after_peri=float((d['E0'] + d['W_peri'] < 0).mean()),
             frac_in_r200=float(d['in_r200_before_peri'].mean()), runtime_s=round(time.time() - t0, 1))
    # consistency with the timing grid (same seeds and N)
    tj = os.path.join('results', 'timing', f"{a.preset}_MW-M31-M33-LMC_N{a.N}_mw{a.mw:g}_m31-{a.m31:g}.json")
    if os.path.exists(tj):
        s['P_merge_timing_grid'] = json.load(open(tj))['P_merge']
    json.dump(s, open(os.path.join(a.outdir, name + '.json'), 'w'), indent=1)
    print(json.dumps(s))
