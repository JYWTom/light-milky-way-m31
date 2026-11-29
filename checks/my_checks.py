"""Two small calculations for the author's independent checks H1 and H3.

H1: Corbelli et al. (2014) give M33's halo as M_h = 4.3e11 Msun inside R_vir (mean density Delta = 93-97 x critical,
    Sect. 6.1 p. 11), with C = 9.5. The orbit model (model/sawala_core.py, line 526) treats every input mass as M200c.
    This converts Corbelli's mass to M200c for the same NFW halo.
H3: The paper's "defensible" light MW uses c = 15-30. This prints the NFW mass inside 20 kpc for a 2e11 Msun (M200c)
    MW at several concentrations, next to the observed value, and the Diemer & Joyce (2019) mean c at that mass.

Usage (from the repository root):  python checks/my_checks.py
"""
import os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # repository root
sys.path.insert(0, os.path.join(ROOT, 'model'))
os.chdir(ROOT)                                                       # paths below are relative to the root
from colossus.cosmology import cosmology
from colossus.halo import mass_defs, profile_nfw, concentration

cosmo = cosmology.setCosmology('planck18')
h = cosmo.h

print('H1. Corbelli M33 halo, converted from Delta = 93 / 95 / 97 x critical to M200c (C = 9.5):')
for d in (93, 95, 97):
    M200, R200, c200 = mass_defs.changeMassDefinition(4.3e11 * h, 9.5, 0.0, f'{d}c', '200c', profile='nfw')
    print(f'  Delta = {d}c: M200c = {M200 / h:.3e} Msun   (c200 = {c200:.2f})')
print('  The runs use M33 = 4.3e11 Msun as M200c.')

print('\nH3. MW with M200c = 2e11 Msun: NFW mass inside 20 kpc')
print('  observed: 1.91 (+0.18 / -0.17) e11 Msun (Posti & Helmi 2019; paper Sect. 1)')
for c in (10, 15, 20, 30):
    p = profile_nfw.NFWProfile(M=2e11 * h, c=c, z=0.0, mdef='200c')
    print(f'  c = {c:2d}: M(<20 kpc) = {p.enclosedMass(20 * h) / h:.3e} Msun')
cmean = concentration.concentration(2e11 * h, '200c', 0.0, model='diemer19')
print(f'  LCDM mean c200c at 2e11 Msun (Diemer & Joyce 2019): {cmean:.2f}; scatter about 0.11-0.16 dex')
