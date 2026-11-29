"""
Mass-definition check: which NFW M200 (c = 10, as in the orbit model) reproduces the enclosed masses measured at
finite radii? Compares the model's MW haloes with Jiao+2023 (Keplerian decline), Erkal+2019 and Vasiliev+2021.
Analytic, milliseconds. Uses colossus with the same cosmology (planck18) and mass definition (200c) as the model.
"""
import os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # repository root
sys.path.insert(0, os.path.join(ROOT, 'model'))
os.chdir(ROOT)                                                       # paths below are relative to the root
import numpy as np
from scipy.optimize import brentq
from colossus.cosmology import cosmology
from colossus.halo import profile_nfw

cosmo = cosmology.setCosmology('planck18'); h = cosmo.h

def menc(M200, r_kpc, c=10.0):
    """Enclosed NFW mass [Msun] within physical radius r for halo M200 [Msun] (200c, z=0)."""
    p = profile_nfw.NFWProfile(M=M200 * h, c=c, z=0.0, mdef='200c')
    return p.enclosedMass(r_kpc * h) / h

def r200(M200, c=10.0):
    p = profile_nfw.NFWProfile(M=M200 * h, c=c, z=0.0, mdef='200c')
    return p.par['rs'] * c / h

print("Model haloes (c = 10):")
print(f"{'M200 [1e11]':>11} {'r200 [kpc]':>10} {'M(<26.5)':>9} {'M(<50)':>8} {'M(<100)':>8}   [1e11 Msun]")
for M in (2, 3, 4, 5, 6, 8, 10, 14):
    print(f"{M:11.0f} {r200(M*1e11):10.0f} {menc(M*1e11,26.5)/1e11:9.2f} {menc(M*1e11,50)/1e11:8.2f} {menc(M*1e11,100)/1e11:8.2f}")

constraints = [  # (label, radius kpc, enclosed mass Msun, lo, hi)
    ("Jiao+23 total (taken as M(<26.5 kpc))", 26.5, 2.06e11, 2.06e11 - 0.13e11, 2.06e11 + 0.24e11),
    ("Jiao+23 strict upper limit (M(<26.5))", 26.5, 5.4e11, None, None),
    ("Erkal+19 M(<50 kpc)", 50.0, 3.80e11, 3.69e11, 3.94e11),
    ("Vasiliev+21 M(<100 kpc)", 100.0, 5.6e11, 5.2e11, 6.0e11),
]
print("\nNFW (c = 10) M200 that reproduces each enclosed-mass constraint:")
for lab, r, m, lo, hi in constraints:
    f = lambda logM, target: menc(10**logM, r) - target
    sol = lambda t: 10**brentq(f, 10.0, 14.0, args=(t,)) / 1e11
    s = f"{sol(m):6.2f}"
    if lo: s += f"  (range {sol(lo):.2f}-{sol(hi):.2f})"
    print(f"  {lab:42s} -> M200 = {s}  x1e11 Msun")
for c in (5, 15, 20):
    f = lambda logM: menc(10**logM, 26.5, c) - 2.06e11
    print(f"  [c={c:2d}] Jiao total as M(<26.5) -> M200 = {10**brentq(f, 10, 14)/1e11:.2f} x1e11")

# Round 2 (2026-11-26): enclosed masses of the compact light-MW haloes used in round2.sh (R5)
import json, os
print("\nCompact light MW, M200 = 2e11 (round2 R5):")
cmp = {}
for c in (10, 15, 20, 30):
    p = profile_nfw.NFWProfile(M=2e11 * h, c=c, z=0.0, mdef='200c')
    rs = p.par['rs'] / h
    cmp[c] = dict(r_s_kpc=float(rs), M_lt20=float(menc(2e11, 20, c)), M_lt26p5=float(menc(2e11, 26.5, c)),
                  M_lt50=float(menc(2e11, 50, c)))
    print(f"  c={c:2d}: r_s={rs:5.1f} kpc  M(<20)={cmp[c]['M_lt20']/1e11:.2f}  M(<26.5)={cmp[c]['M_lt26p5']/1e11:.2f}"
          f"  M(<50)={cmp[c]['M_lt50']/1e11:.2f}  [1e11 Msun]")
os.makedirs('results/round2', exist_ok=True)
json.dump(cmp, open('results/round2/compact_mw_enclosed_mass.json', 'w'), indent=1)
