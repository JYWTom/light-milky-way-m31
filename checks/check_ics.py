import os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # repository root
sys.path.insert(0, os.path.join(ROOT, 'model'))
os.chdir(ROOT)                                                       # paths below are relative to the root
# Equivalence check: fast vectorised ICs vs the notebook's per-sample CreateICs (N=6, seconds only).
import contextlib, io, time, numpy as np, run_model as rm, sawala_core as sc
rm._set_globals(20, 20)
for preset in ('sawala', 'wu'):
    p, _ = rm.build_parameters(rm.PRESETS[preset])
    with contextlib.redirect_stdout(io.StringIO()):
        t = time.time(); a = sc.CreateICs(['MW','M31','M33','LMC'], p, 2.0, 6, ''); t1 = time.time() - t
        t = time.time(); b = rm.create_ics_fast(['MW','M31','M33','LMC'], p, 2.0, 6); t2 = time.time() - t
    dp = max(np.max(np.abs(np.array(a['positions'][s]) - np.array(b['positions'][s]))) for s in range(6))
    dv = max(np.max(np.abs(np.array(a['velocities'][s]) - np.array(b['velocities'][s]))) for s in range(6))
    dm = max(np.max(np.abs(np.array(a['masses'][s]) - np.array(b['masses'][s]))) for s in range(6))
    print(f"{preset}: max|dpos|={dp:.2e} kpc  max|dvel|={dv:.2e} km/s  max|dmass|={dm:.1e}  t_orig={t1:.2f}s t_fast={t2:.2f}s")
