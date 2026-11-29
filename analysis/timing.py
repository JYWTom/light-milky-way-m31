"""
Experiment E3a: classical timing-argument (TA) mass of the MW+M31 pair for each proper-motion solution,
computed from the *same* Monte Carlo initial conditions as the orbit model (Kahn & Woltjer 1959, with the
transverse velocity included: Keplerian ellipse, time since pericentre = age of the Universe, M31 currently
approaching, i.e. past apocentre). No cosmological constant (classical form).

Light computation (seconds): vectorised astropy transform + per-sample root finding.
"""
import os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # repository root
sys.path.insert(0, os.path.join(ROOT, 'model'))
os.chdir(ROOT)                                                       # paths below are relative to the root
import contextlib, io, json, os
import numpy as np
from scipy.optimize import brentq
import run_model as rm, sawala_core as sc

G = 43007.0                 # kpc (km/s)^2 / (1e10 Msun), same constant as the orbit code
T_UNIT_GYR = 0.977792       # 1 kpc/(km/s) in Gyr
T_AGE = 13.8 / T_UNIT_GYR   # age of the Universe in code time units

def t_since_pericentre(M, r, vr, vt):
    """Time since pericentre on an approaching Kepler orbit (code units); inf if unbound."""
    mu = G * M
    E = 0.5 * (vr**2 + vt**2) - mu / r
    if E >= 0:
        return np.inf
    a = -mu / (2 * E)
    e = np.sqrt(max(0.0, 1 - (r * vt)**2 / (mu * a)))
    cosE = np.clip((1 - r / a) / e, -1, 1)
    eta = 2 * np.pi - np.arccos(cosE)          # approaching branch (vr < 0): eta in (pi, 2pi)
    return np.sqrt(a**3 / mu) * (eta - e * np.sin(eta))

def ta_mass(r, vr, vt):
    f = lambda logM: t_since_pericentre(10**logM, r, vr, vt) - T_AGE
    return 10**brentq(f, 1.0, 4.0)             # 1e11 .. 1e14 Msun in code units (1e10 Msun)

out = {}
rm._set_globals(20, 20)
for preset in ('sawala', 'wu'):
    p, _ = rm.build_parameters(rm.PRESETS[preset])
    with contextlib.redirect_stdout(io.StringIO()):
        ics = rm.create_ics_fast(['MW', 'M31'], p, 2.0, 2500)
    pos = np.array([s[1] for s in ics['positions']]) - np.array([s[0] for s in ics['positions']])
    vel = np.array([s[1] for s in ics['velocities']]) - np.array([s[0] for s in ics['velocities']])
    r = np.linalg.norm(pos, axis=1)
    vr = np.sum(pos * vel, axis=1) / r
    vt = np.sqrt(np.maximum(np.sum(vel**2, axis=1) - vr**2, 0))
    M = np.array([ta_mass(*x) for x in zip(r, vr, vt)]) / 100.0      # -> 1e12 Msun
    q = lambda x: np.percentile(x, [16, 50, 84])
    out[preset] = dict(r_kpc=q(r).tolist(), vr_kms=q(vr).tolist(), vt_kms=q(vt).tolist(), M_TA_1e12=q(M).tolist())
    print(f"{preset:6s}  r={q(r)[1]:.0f} kpc  v_r={q(vr)[1]:.1f} km/s  v_t={q(vt)[1]:.1f} (+{q(vt)[2]-q(vt)[1]:.0f}/-{q(vt)[1]-q(vt)[0]:.0f}) km/s"
          f"  M_TA={q(M)[1]:.2f} (+{q(M)[2]-q(M)[1]:.2f}/-{q(M)[1]-q(M)[0]:.2f}) e12 Msun")
os.makedirs('results/timing', exist_ok=True)
json.dump(out, open('results/timing/ta_masses.json', 'w'), indent=1)
