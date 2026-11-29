"""Round 2 (2026-11-26): fraction of Monte Carlo samples whose MW-M31 transverse velocity exceeds the
66.5 km/s above which Zhou et al. (2026) find Hubble expansion matters. Same initial conditions as timing.py
(N = 2500, 2-sigma clipping). No orbit integration."""
import os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # repository root
sys.path.insert(0, os.path.join(ROOT, 'model'))
os.chdir(ROOT)                                                       # paths below are relative to the root
import contextlib, io, json, os
import numpy as np
import run_model as rm
rm._set_globals(20, 20)
out = {}
for preset in ('sawala', 'wu'):
    p, _ = rm.build_parameters(rm.PRESETS[preset])
    with contextlib.redirect_stdout(io.StringIO()):
        ics = rm.create_ics_fast(['MW', 'M31'], p, 2.0, 2500)
    pos = np.array([s[1] for s in ics['positions']]) - np.array([s[0] for s in ics['positions']])
    vel = np.array([s[1] for s in ics['velocities']]) - np.array([s[0] for s in ics['velocities']])
    r = np.linalg.norm(pos, axis=1); vr = np.sum(pos * vel, axis=1) / r
    vt = np.sqrt(np.maximum(np.sum(vel**2, axis=1) - vr**2, 0))
    out[preset] = dict(median_vt=float(np.median(vt)), frac_vt_gt_66p5=float((vt > 66.5).mean()), N=2500)
    print(preset, out[preset])
json.dump(out, open('results/round2/vt_fraction.json', 'w'), indent=1)
