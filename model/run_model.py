"""
Driver for Sawala et al. (2025) semi-analytic MW-M31 model (sawala_core.py, extracted verbatim
from github.com/TillSawala/MW-M31 @ e04820e).

Changes relative to the notebook are purely computational and do not alter the physics:
  1. SkyCoord.from_name() results are cached (the notebook queries Sesame once per sample per galaxy).
  2. Samples are integrated in parallel chunks and orbits are discarded after merger statistics are
     computed (the notebook holds all orbits in memory: ~2.4 GB at N=2500).
Initial conditions are generated exactly as in the notebook (CreateICs, same seeds), so a given
(parameters, N_s, clip_sigma) gives the same Monte Carlo sample as the original code.

Usage examples:
  python run_model.py --preset sawala --galaxies MW M31 M33 LMC --N 2500
  python run_model.py --preset wu     --galaxies MW M31 M33 LMC --N 2500
"""
import argparse, json, os, time
# One BLAS/OpenMP thread per worker process: the per-sample arrays are tiny (4 bodies), so
# multithreaded BLAS only causes oversubscription when many worker processes run in parallel.
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, 'coord_cache.json')

import sawala_core as sc
from astropy.coordinates import SkyCoord
import astropy.units as u

# ---------------------------------------------------------------- coordinate cache
def _load_cache():
    if os.path.exists(CACHE):
        return json.load(open(CACHE))
    cache = {}
    for name in ['M31', 'M33', 'LMC', 'SMC']:
        c = SkyCoord.from_name(name)   # same call the notebook makes
        cache[name] = [c.ra.deg, c.dec.deg]
    json.dump(cache, open(CACHE, 'w'), indent=1)
    return cache

_COORDS = _load_cache()
def _cached_from_name(name, *a, **k):
    ra, dec = _COORDS[name]
    return SkyCoord(ra=ra*u.deg, dec=dec*u.deg, frame='icrs')
sc.SkyCoord.from_name = staticmethod(_cached_from_name)

# ---------------------------------------------------------------- parameters
PARAM_NAMES = ['m_MW_mean','m_MW_sigma','c_MW_mean','c_MW_sigma',
 'm_M31_mean','m_M31_sigma','dmod_M31_mean','dmod_M31_sigma','pm_ra_cosdec_M31_mean','pm_ra_cosdec_M31_sigma',
 'pm_dec_M31_mean','pm_dec_M31_sigma','vr_M31_mean','vr_M31_sigma','c_M31_mean','c_M31_sigma',
 'm_M33_mean','m_M33_sigma','dmod_M33_mean','dmod_M33_sigma','pm_ra_cosdec_M33_mean','pm_ra_cosdec_M33_sigma',
 'pm_dec_M33_mean','pm_dec_M33_sigma','vr_M33_mean','vr_M33_sigma','c_M33_mean','c_M33_sigma',
 'm_LMC_mean','m_LMC_sigma','dmod_LMC_mean','dmod_LMC_sigma','pm_ra_cosdec_LMC_mean','pm_ra_cosdec_LMC_sigma',
 'pm_dec_LMC_mean','pm_dec_LMC_sigma','vr_LMC_mean','vr_LMC_sigma','c_LMC_mean','c_LMC_sigma',
 'm_SMC_mean','m_SMC_sigma','dmod_SMC_mean','dmod_SMC_sigma','pm_ra_cosdec_SMC_mean','pm_ra_cosdec_SMC_sigma',
 'pm_dec_SMC_mean','pm_dec_SMC_sigma','vr_SMC_mean','vr_SMC_sigma','c_SMC_mean','c_SMC_sigma']

# Wu, Huang, Zhang, Sun & Shao 2026, ApJL 1001, L19, Table 1 (read from IOPscience 2026-11-23).
# Masses in units of 1e10 Msun (code units). PMs in microarcsec/yr.
WU2026 = dict(c_M31_mean=15.0, c_M31_sigma=2.5,
              pm_ra_cosdec_M31_mean=45.9, pm_ra_cosdec_M31_sigma=8.1,
              pm_dec_M31_mean=-20.5, pm_dec_M31_sigma=6.6,
              pm_ra_cosdec_M33_mean=30.6, pm_ra_cosdec_M33_sigma=5.7,
              pm_dec_M33_mean=19.0, pm_dec_M33_sigma=5.7)

PRESETS = {'sawala': {}, 'wu': WU2026}

def build_parameters(overrides):
    import contextlib, io
    with contextlib.redirect_stdout(io.StringIO()):
        p = sc.DefineParameters('fiducial', ['MW', 'M31', 'M33', 'LMC'])
    d = dict(zip(PARAM_NAMES, p))
    for k, v in overrides.items():
        assert k in d, k
        d[k] = v
    return [d[k] for k in PARAM_NAMES], d

# ---------------------------------------------------------------- fast initial conditions
def create_ics_fast(galaxies, params, clip_sigma, N_s):
    """
    Same initial conditions as sc.CreateICs, but the sky -> Galactocentric transforms are done in one
    vectorised astropy call per galaxy instead of one call per sample (the serial bottleneck).
    The notebook's CreateICs still does all the random sampling (same seeds, same order); we only
    intercept its calls to get_galaxy_coordinates, record the arguments, and evaluate them afterwards.
    """
    calls = []
    original = sc.get_galaxy_coordinates
    def deferred(Galaxy, d_mod, pm_ra_cosdec, pm_dec, vr):
        calls.append((Galaxy, d_mod, pm_ra_cosdec, pm_dec, vr))
        return ('__deferred__', len(calls) - 1), None
    sc.get_galaxy_coordinates = deferred
    try:
        ICs = sc.CreateICs(galaxies, params, clip_sigma, N_s, suffix='')
    finally:
        sc.get_galaxy_coordinates = original
    from astropy.coordinates import Galactocentric, Distance
    results = [None] * len(calls)
    for name in set(c[0] for c in calls):
        idx = [i for i, c in enumerate(calls) if c[0] == name]
        ra, dec = _COORDS[name]
        arr = np.array([calls[i][1:] for i in idx], dtype=float)
        sky = SkyCoord(ra=np.full(len(idx), ra) * u.deg, dec=np.full(len(idx), dec) * u.deg, frame='icrs',
                       distance=Distance(distmod=arr[:, 0] * u.mag),
                       pm_ra_cosdec=arr[:, 1] * u.uas / u.yr, pm_dec=arr[:, 2] * u.uas / u.yr,
                       radial_velocity=arr[:, 3] * u.km / u.s)
        gal = sky.transform_to(Galactocentric())
        for j, i in enumerate(idx):
            results[i] = ([gal.x.value[j], gal.y.value[j], gal.z.value[j]],
                          [gal.v_x.value[j], gal.v_y.value[j], gal.v_z.value[j]])
    for s in range(N_s):
        for g in range(len(ICs['positions'][s])):
            p = ICs['positions'][s][g]
            if isinstance(p, tuple) and p[0] == '__deferred__':
                ICs['positions'][s][g], ICs['velocities'][s][g] = results[p[1]]
    return ICs

# ---------------------------------------------------------------- worker
def _set_globals(softening, merger_threshold, t_end=10.0):
    sc.softening = softening
    sc.merger_threshold = merger_threshold
    sc.save_observables = False
    # Integration length (added 2026-11-26). The notebook hard-codes tEnd = 10 Gyr; IntegrateOrbits and
    # calculate_mergers read the module globals Nt and t_all, so changing them only extends the time axis.
    sc.tEnd = t_end
    sc.Nt = int(np.ceil(t_end / sc.dt))
    sc.t_all = np.arange(sc.Nt + 1) * sc.dt

def track_remnants(orbits, existence):
    """
    Bookkeeping only (added 2026-11-26; physics untouched). calculate_mergers counts an MW-M31 merger as soon
    as the MW *or* M31 disappears, even when a third body (the LMC or M33) absorbed the MW. Here every removal
    event is attributed to the absorbing body (the surviving body nearest to the removed one at its last saved
    step) and merged bodies are joined (union-find). The MW-M31 merger is then the first event after which the
    MW's and M31's material belong to the same body, i.e. a remnant such as LMC+MW is followed until it merges
    with M31. Returns per sample: tracked merger step (-1 if none), index of the body that absorbed the MW
    (-1 if never absorbed) and the MW-M31 minimum separation while both exist.
    Note: the original code never zeroes the final existence entry, so the last step is excluded.
    """
    n, ng, _, nt1 = orbits.shape
    idx_tr = -np.ones(n, dtype=int); absorber_mw = -np.ones(n, dtype=int)
    for s in range(n):
        e = existence[s][:, :-1]
        gone = {}
        for b in range(ng):
            z = np.where(e[b] == 0)[0]
            if len(z):
                gone[b] = z[0]
        parent = list(range(ng))
        def find(x):
            while parent[x] != x:
                x = parent[x]
            return x
        for b, k in sorted(gone.items(), key=lambda kv: kv[1]):
            kp = max(k - 1, 0)
            cands = [o for o in range(ng) if o != b and (o not in gone or gone[o] > k)]
            if not cands:
                continue
            d = [np.linalg.norm(orbits[s, o, :, kp] - orbits[s, b, :, kp]) for o in cands]
            a = cands[int(np.argmin(d))]
            if b == 0:
                absorber_mw[s] = a
            parent[find(b)] = find(a)
            if idx_tr[s] < 0 and find(0) == find(1):
                idx_tr[s] = k
    return idx_tr, absorber_mw

def _work(args):
    chunk, galaxies, df, softening, merger_threshold, t_end = args
    _set_globals(softening, merger_threshold, t_end)
    orbits, vels, existence = sc.IntegrateOrbits(chunk, df)
    n = len(chunk['masses'])
    res = sc.calculate_mergers(galaxies, orbits, existence, n)
    idx_tr, absorber_mw = track_remnants(orbits, existence)
    return [np.asarray(r) for r in res] + [idx_tr, absorber_mw]

def run(galaxies, overrides, N_s=2500, clip_sigma=2.0, df='proportional',
        softening=20, merger_threshold=20, nproc=None, chunk=25, quiet=True, t_end=10.0):
    _set_globals(softening, merger_threshold, t_end)
    params, pdict = build_parameters(overrides)
    import contextlib, io
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        ICs = create_ics_fast(galaxies, params, clip_sigma, N_s)
    chunks = []
    for a in range(0, N_s, chunk):
        chunks.append(({k: v[a:a+chunk] for k, v in ICs.items()}, galaxies, df, softening, merger_threshold, t_end))
    os.environ.setdefault('TQDM_DISABLE', '1')
    with Pool(nproc or os.cpu_count()) as pool:
        parts = pool.map(_work, chunks)
    res = [np.concatenate([p[i] for p in parts]) for i in range(11)]
    keys = ['dmin_M31_MW','t_m_M31_MW','idx_merger_M31_MW','dmin_LMC_MW','t_m_LMC_MW','idx_merger_LMC_MW',
            'dmin_M33_M31','t_m_M33_M31','idx_merger_M33_M31','idx_merger_M31_MW_tracked','absorber_of_MW']
    out = dict(zip(keys, res))
    merged = out['idx_merger_M31_MW'] > 0
    p = merged.mean()
    tr = out['idx_merger_M31_MW_tracked']
    t_tr = np.where(tr > 0, tr * sc.dt, np.inf)
    t_raw = np.where(merged, out['idx_merger_M31_MW'] * sc.dt, np.inf)
    horizons = sorted(set([h for h in (5, 10, 14, 20) if h <= t_end + 1e-9] + [t_end]))
    out['summary'] = dict(galaxies=galaxies, N_s=N_s, clip_sigma=clip_sigma, df=df, softening=softening,
                          merger_threshold=merger_threshold,
                          P_merge=float(p), P_merge_binom_err=float(np.sqrt(p*(1-p)/N_s)),
                          median_t_merge_Gyr=float(np.median(out['t_m_M31_MW'][merged])) if merged.any() else None,
                          overrides=overrides, t_end_Gyr=t_end,
                          # added 2026-11-26: remnant-tracked MW-M31 merger (see track_remnants)
                          P_merge_tracked=float((tr > 0).mean()),
                          frac_MW_absorbed_by_LMC_or_M33=float(np.isin(out['absorber_of_MW'], [2, 3]).mean()),
                          P_raw_by_horizon={str(h): float((t_raw <= h).mean()) for h in horizons},
                          P_tracked_by_horizon={str(h): float((t_tr <= h).mean()) for h in horizons})
    out['ICs_masses'] = np.array(ICs['masses'], dtype=object)
    return out

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--preset', default='sawala', choices=list(PRESETS))
    ap.add_argument('--galaxies', nargs='+', default=['MW', 'M31', 'M33', 'LMC'])
    ap.add_argument('--N', type=int, default=2500)
    ap.add_argument('--clip', type=float, default=2.0)
    ap.add_argument('--df', default='proportional')
    ap.add_argument('--tag', default='')
    ap.add_argument('--chunk', type=int, default=25)
    ap.add_argument('--nproc', type=int, default=None)
    ap.add_argument('--mw', type=float, default=None,
                    help='fix the MW M200 to this value in units of 1e11 Msun (sigma set to ~0)')
    ap.add_argument('--set', nargs='*', default=[], metavar='KEY=VALUE',
                    help='override any parameter in PARAM_NAMES (code units: masses in 1e10 Msun)')
    ap.add_argument('--outdir', default='results')
    ap.add_argument('--soft', type=float, default=20, help='gravitational softening [kpc]')
    ap.add_argument('--thresh', type=float, default=20, help='merger threshold [kpc]')
    ap.add_argument('--tend', type=float, default=10, help='integration length [Gyr] (notebook default 10)')
    a = ap.parse_args()
    overrides = dict(PRESETS[a.preset])
    if a.mw is not None:
        overrides.update(m_MW_mean=10.0 * a.mw, m_MW_sigma=1e-6)   # 1e11 Msun -> code units (1e10 Msun)
    for kv in a.set:
        k, v = kv.split('='); overrides[k] = float(v)
    t0 = time.time()
    out = run(a.galaxies, overrides, N_s=a.N, clip_sigma=a.clip, df=a.df, nproc=a.nproc, chunk=a.chunk,
              softening=a.soft, merger_threshold=a.thresh, t_end=a.tend)
    s = out['summary']; s['preset'] = a.preset; s['runtime_s'] = round(time.time() - t0, 1)
    s['M_MW_fixed_1e11'] = a.mw
    outdir = os.path.join(os.path.dirname(HERE), a.outdir); os.makedirs(outdir, exist_ok=True)   # relative to the repository root
    mw_tag = f"_mw{a.mw:g}" if a.mw is not None else ''
    t_tag = f"_t{a.tend:g}" if a.tend != 10 else ''
    name = f"{a.preset}_{'-'.join(a.galaxies)}_N{a.N}{mw_tag}{t_tag}{a.tag}"
    masses = np.array([list(m) for m in out['ICs_masses']], dtype=float)   # per-sample masses (1e10 Msun), galaxy order as in CreateICs
    np.savez(os.path.join(outdir, name + '.npz'), sample_masses=masses,
             **{k: v for k, v in out.items() if k not in ('summary', 'ICs_masses')})
    json.dump(s, open(os.path.join(outdir, name + '.json'), 'w'), indent=1)
    print(json.dumps(s, indent=1))
