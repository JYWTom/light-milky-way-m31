# AUTO-EXTRACTED from Sawala et al. galaxies.ipynb (github.com/TillSawala/MW-M31, commit e04820e, GPL-3.0).
# Code cells [4, 6, 8, 10, 12, 13, 15, 16, 17, 18, 19, 20, 22, 23, 26, 27, 28] copied verbatim; plotting cells omitted. Do not edit here: wrap/override in run_model.py.

# ---- notebook cell [4] ----
import numpy as np
from tqdm import tqdm
import math
import os

from scipy.stats import truncnorm

import astropy.units as u
from astropy.coordinates import Galactocentric
from astropy.coordinates import galactocentric_frame_defaults
from astropy import coordinates as coord
from astropy.coordinates import SkyCoord
from astropy.coordinates import Distance

from colossus.cosmology import cosmology
from colossus.halo import profile_nfw

import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.ticker as mtick
from matplotlib.ticker import FuncFormatter
from matplotlib.colors import LinearSegmentedColormap

from scipy.ndimage import gaussian_filter
import matplotlib.cm as cm
from matplotlib.colors import LogNorm

from PIL import Image
from PIL import ImageChops

# ---- notebook cell [6] ----
# choose between different formats.
fig_format = '.pdf'

# directories (below the directory where this programme is located)
plots_root = 'figures' # the directory where the figures will be put. Attempt to create if it does not exist.
orbits_dir = 'orbits'  # the directory where the orbits will be put. Attempt to create if it does not exist.

# Parameters of the time integration. Changing this requires re-running the orbital integration.
tEnd      = 10     # time at which simulation ends in Gyr
dt        = .001   # timestep in Gyr
Nt = int(np.ceil(tEnd/dt))
t_all = np.arange(Nt+1)*dt

cosmo = cosmology.setCosmology('planck18') 

G = 43007 # Gravitational constant in appropriate units. Don't change this!

# size of the bitmap images
N_pixels = 1200

# color maps

# "yellows" color map
colors = [
    (235/256, 215/256, 0/256),  # dark
    (255/256, 247/256, 36/256)  # bright
]

cmapyellow = LinearSegmentedColormap.from_list('yellows', colors, N=256)

# "oranges" color map
colors = [
    (255/256, 138/256, 36/256),  # dark
    (256/256, 201/256, 94/256)  # bright
]

cmaporange = LinearSegmentedColormap.from_list('oranges', colors, N=256)

cmapMW = cm.viridis
cmapMW.set_under('black')

cmapM31 = cm.magma
cmapM31.set_under('black')

cmapLMC = cm.YlGnBu_r
cmapLMC.set_under('black')

cmapM33 = cm.Blues_r
cmapM33.set_under('black')

cmapalt_M31 = cm.RdPu_r
cmapalt_M31.set_under('black')

cmapalt_MW = cmaporange
cmapalt_MW.set_under('black')

cmapMW_premerger = cmapyellow
cmapMW_premerger.set_under('black')

cmapMW_postmerger = cm.Greens_r
cmapMW_postmerger.set_under('black')

cmapM31_premerger = cm.PuRd_r
cmapM31_premerger.set_under('black')

cmapM31_postmerger = cm.Purples_r
cmapM31_postmerger.set_under('black')

# ---- notebook cell [8] ----
test = galactocentric_frame_defaults.set('v4.0') 
print (Galactocentric())
test = Galactocentric()
print (test.frame_attribute_references)

# ---- notebook cell [10] ----
def indexes(galaxies):
    """
    Returns the array indices of the optional galaxies
    """
    idx_LMC = -1
    idx_M33 = -1
    idx_SMC = -1
    
    if 'LMC' in galaxies:
        idx_LMC = 2
    if 'M33' in galaxies: # but not the LMC
        idx_M33 = 2
    if 'LMC' in galaxies and 'M33' in galaxies: # both 
        idx_LMC = 2; idx_M33 = 3

    return idx_LMC, idx_M33, idx_SMC

# ---- notebook cell [12] ----
def DefineParameters(variant, galaxies):
    """
    Sets the values of observational parameters.
    """

    # Fiducial model:

    # MW
    m_MW_mean, m_MW_sigma = (100, 20)
    c_MW_mean, c_MW_sigma = (10, 2)
    
    # M31
    m_M31_mean, m_M31_sigma = (130, 40) 
    dmod_M31_mean, dmod_M31_sigma = (24.407, 0.032)
    pm_ra_cosdec_M31_mean, pm_ra_cosdec_M31_sigma = (48.9, 10.5) 
    pm_dec_M31_mean, pm_dec_M31_sigma = (-36.9, 8.1)
    vr_M31_mean, vr_M31_sigma = (-301, 1)
    c_M31_mean, c_M31_sigma = (10, 2)

    # M33
    m_M33_mean, m_M33_sigma = (30, 10)
    dmod_M33_mean, dmod_M33_sigma = (24.67, 0.07)
    pm_ra_cosdec_M33_mean, pm_ra_cosdec_M33_sigma = (31, 19)
    pm_dec_M33_mean, pm_dec_M33_sigma = (-29, 16)
    vr_M33_mean, vr_M33_sigma = (-179.2, 1.8) 
    c_M33_mean, c_M33_sigma = (10,2)
    
    # LMC
    m_LMC_mean, m_LMC_sigma = (15., 5.)
    dmod_LMC_mean, dmod_LMC_sigma = (18.477, 0.026)
    pm_ra_cosdec_LMC_mean, pm_ra_cosdec_LMC_sigma = (1910, 20) 
    pm_dec_LMC_mean, pm_dec_LMC_sigma = (229, 47) 
    vr_LMC_mean, vr_LMC_sigma = (262.2, 3.4)
    c_LMC_mean, c_LMC_sigma = (10,2)

    # SMC
    m_SMC_mean, m_SMC_sigma = (1.5, 0.5)
    dmod_SMC_mean, dmod_SMC_sigma = (18.99, 0.03)
    pm_ra_cosdec_SMC_mean, pm_ra_cosdec_SMC_sigma = (772, 63) 
    pm_dec_SMC_mean, pm_dec_SMC_sigma = (-1117, 61) 
    vr_SMC_mean, vr_SMC_sigma = (145.6, 0.6)
    c_SMC_mean, c_SMC_sigma = (10,2)

    idx_LMC, idx_M33, idx_SMC = indexes(galaxies)

    # variants have different combinations of observational values
    
    match variant:
        case 'fiducial':
            print ('fiducial (all default values)')

        case 'vdM2019':
            pm_ra_cosdec_M31_mean, pm_ra_cosdec_M31_sigma = (49, 11)
            pm_dec_M31_mean, pm_dec_M31_sigma = (-38, 11)
            print ('Van der Marel 2019')

    
        case 'low-vt':     # M31 proper motions that result in the lowest v_t with all other parameters at their most likely values.
            pm_ra_cosdec_M31_mean = 38.8
            pm_dec_M31_mean = -28.8
            print ('low vt')
    
        case _:
            print("undefined variant, fiducial is used")

    return (list([m_MW_mean, m_MW_sigma, c_MW_mean, c_MW_sigma, m_M31_mean, m_M31_sigma, dmod_M31_mean, dmod_M31_sigma, pm_ra_cosdec_M31_mean, pm_ra_cosdec_M31_sigma, pm_dec_M31_mean, pm_dec_M31_sigma,
            vr_M31_mean, vr_M31_sigma, c_M31_mean, c_M31_sigma,
            m_M33_mean, m_M33_sigma, dmod_M33_mean, dmod_M33_sigma,
            pm_ra_cosdec_M33_mean, pm_ra_cosdec_M33_sigma, pm_dec_M33_mean, pm_dec_M33_sigma,
            vr_M33_mean, vr_M33_sigma, c_M33_mean, c_M33_sigma,
            m_LMC_mean, m_LMC_sigma, dmod_LMC_mean, dmod_LMC_sigma,
            pm_ra_cosdec_LMC_mean, pm_ra_cosdec_LMC_sigma, pm_dec_LMC_mean, pm_dec_LMC_sigma,
            vr_LMC_mean, vr_LMC_sigma, c_LMC_mean, c_LMC_sigma,
            m_SMC_mean, m_SMC_sigma, dmod_SMC_mean, dmod_SMC_sigma,
            pm_ra_cosdec_SMC_mean, pm_ra_cosdec_SMC_sigma, pm_dec_SMC_mean, pm_dec_SMC_sigma,
            vr_SMC_mean, vr_SMC_sigma, c_SMC_mean, c_SMC_sigma
            ]))
                
    

# ---- notebook cell [13] ----
def get_galaxy_coordinates(Galaxy, d_mod, pm_ra_cosdec, pm_dec, vr):

    """
    Get Galaxy's coordinates and transform into galactocentric frame.
    """
    
    coo=(SkyCoord.from_name(Galaxy))
    sky=SkyCoord(ra=coo.ra,dec=coo.dec,frame='icrs',distance=Distance(distmod=d_mod*u.mag),
                 pm_ra_cosdec=pm_ra_cosdec*u.uas/u.yr, pm_dec=pm_dec*u.uas/u.yr,radial_velocity=vr*u.km/u.s)

    gal=sky.transform_to(Galactocentric()) #convert ICRS coordinates to Galactocentric coordinates
    pos = [gal.x.value,gal.y.value,gal.z.value] #positions array for the concerned galaxy
    vel = [gal.v_x.value, gal.v_y.value, gal.v_z.value] #velocities array

    return pos, vel #returns coordinates

# ---- notebook cell [15] ----
def CreateICs(galaxies, parameters, clip_sigma, N_s, suffix):

    """
    Function for creating the initial conditions (MC samples)

    We reset the random seed to the index of the sample, in order to get reproducible values even when the parameters change.
    To allow repeatability, we also generate samples for all galaxies each time, even if only two or three galaxies are required.
    """

    m_MW_mean, m_MW_sigma, c_MW_mean, c_MW_sigma, \
    m_M31_mean, m_M31_sigma, dmod_M31_mean, dmod_M31_sigma, pm_ra_cosdec_M31_mean, pm_ra_cosdec_M31_sigma, \
    pm_dec_M31_mean, pm_dec_M31_sigma, vr_M31_mean, vr_M31_sigma, c_M31_mean, c_M31_sigma, \
    m_M33_mean, m_M33_sigma, dmod_M33_mean, dmod_M33_sigma, pm_ra_cosdec_M33_mean, pm_ra_cosdec_M33_sigma, \
    pm_dec_M33_mean, pm_dec_M33_sigma, vr_M33_mean, vr_M33_sigma, c_M33_mean, c_M33_sigma, \
    m_LMC_mean, m_LMC_sigma, dmod_LMC_mean, dmod_LMC_sigma, pm_ra_cosdec_LMC_mean, pm_ra_cosdec_LMC_sigma, \
    pm_dec_LMC_mean, pm_dec_LMC_sigma, vr_LMC_mean, vr_LMC_sigma, c_LMC_mean, c_LMC_sigma, \
    m_SMC_mean, m_SMC_sigma, dmod_SMC_mean, dmod_SMC_sigma, pm_ra_cosdec_SMC_mean, pm_ra_cosdec_SMC_sigma, \
    pm_dec_SMC_mean, pm_dec_SMC_sigma, vr_SMC_mean, vr_SMC_sigma, c_SMC_mean, c_SMC_sigma = parameters[:]

    ICs = {'masses': [], 'positions': [], 'velocities': [], 'concentrations': []}
     
    # create the samples:
    
    k = 0  ; np.random.seed(k) ; m_MW = truncnorm( -clip_sigma, clip_sigma, loc=m_MW_mean, scale=m_MW_sigma).rvs(N_s)
    k += 1  ; np.random.seed(k) ; c_MW = truncnorm( -clip_sigma, clip_sigma, loc=c_MW_mean, scale=c_MW_sigma).rvs(N_s)
    
    k += 1 ; np.random.seed(k) ; dmod_M31 = truncnorm( -clip_sigma, clip_sigma, loc=dmod_M31_mean, scale=dmod_M31_sigma).rvs(N_s)
    k += 1 ; np.random.seed(k) ; pm_ra_cosdec_M31 = truncnorm( -clip_sigma, clip_sigma, loc=pm_ra_cosdec_M31_mean, scale=pm_ra_cosdec_M31_sigma).rvs(N_s)
    k += 1 ; np.random.seed(k) ; pm_dec_M31 = truncnorm( -clip_sigma, clip_sigma, loc=pm_dec_M31_mean, scale=pm_dec_M31_sigma).rvs(N_s)
    k += 1 ; np.random.seed(k) ; vr_M31 = truncnorm( -clip_sigma, clip_sigma, loc=vr_M31_mean, scale=vr_M31_sigma).rvs(N_s)
    k += 1 ; np.random.seed(k) ; m_M31 = truncnorm( -clip_sigma, clip_sigma, loc=m_M31_mean, scale=m_M31_sigma).rvs(N_s)
    k += 1 ; np.random.seed(k) ; c_M31 = truncnorm( -clip_sigma, clip_sigma, loc=c_M31_mean, scale=c_M31_sigma).rvs(N_s)
    
    k += 1 ; np.random.seed(k) ; dmod_LMC = truncnorm( -clip_sigma, clip_sigma, loc=dmod_LMC_mean, scale=dmod_LMC_sigma).rvs(N_s)
    k += 1 ; np.random.seed(k) ; pm_ra_cosdec_LMC = truncnorm( -clip_sigma, clip_sigma, loc=pm_ra_cosdec_LMC_mean, scale=pm_ra_cosdec_LMC_sigma).rvs(N_s)
    k += 1 ; np.random.seed(k) ; pm_dec_LMC = truncnorm( -clip_sigma, clip_sigma, loc=pm_dec_LMC_mean, scale=pm_dec_LMC_sigma).rvs(N_s)
    k += 1 ; np.random.seed(k) ; vr_LMC = truncnorm( -clip_sigma, clip_sigma, loc=vr_LMC_mean, scale=vr_LMC_sigma).rvs(N_s)
    k += 1 ; np.random.seed(k) ; m_LMC = truncnorm( -clip_sigma, clip_sigma, loc=m_LMC_mean, scale=m_LMC_sigma).rvs(N_s)
    k += 1 ; np.random.seed(k) ; c_LMC = truncnorm( -clip_sigma, clip_sigma, loc=c_LMC_mean, scale=c_LMC_sigma).rvs(N_s)

    k += 1 ; np.random.seed(k) ; dmod_M33 = truncnorm( -clip_sigma, clip_sigma, loc=dmod_M33_mean, scale=dmod_M33_sigma).rvs(N_s)
    k += 1 ; np.random.seed(k) ; pm_ra_cosdec_M33 = truncnorm( -clip_sigma, clip_sigma, loc=pm_ra_cosdec_M33_mean, scale=pm_ra_cosdec_M33_sigma).rvs(N_s)
    k += 1 ; np.random.seed(k) ; pm_dec_M33 = truncnorm( -clip_sigma, clip_sigma, loc=pm_dec_M33_mean, scale=pm_dec_M33_sigma).rvs(N_s)
    k += 1 ; np.random.seed(k) ; vr_M33 = truncnorm( -clip_sigma, clip_sigma, loc=vr_M33_mean, scale=vr_M33_sigma).rvs(N_s)
    k += 1 ; np.random.seed(k) ; m_M33 = truncnorm( -clip_sigma, clip_sigma, loc=m_M33_mean, scale=m_M33_sigma).rvs(N_s)
    k += 1 ; np.random.seed(k) ; c_M33 = truncnorm( -clip_sigma, clip_sigma, loc=c_M33_mean, scale=c_M33_sigma).rvs(N_s)
    
    k += 1 ; np.random.seed(k) ; dmod_SMC = truncnorm( -clip_sigma, clip_sigma, loc=dmod_SMC_mean, scale=dmod_SMC_sigma).rvs(N_s)
    k += 1 ; np.random.seed(k) ; pm_ra_cosdec_SMC = truncnorm( -clip_sigma, clip_sigma, loc=pm_ra_cosdec_SMC_mean, scale=pm_ra_cosdec_SMC_sigma).rvs(N_s)
    k += 1 ; np.random.seed(k) ; pm_dec_SMC = truncnorm( -clip_sigma, clip_sigma, loc=pm_dec_SMC_mean, scale=pm_dec_SMC_sigma).rvs(N_s)
    k += 1 ; np.random.seed(k) ; vr_SMC = truncnorm( -clip_sigma, clip_sigma, loc=vr_SMC_mean, scale=vr_SMC_sigma).rvs(N_s)
    k += 1 ; np.random.seed(k) ; m_SMC = truncnorm( -clip_sigma, clip_sigma, loc=m_SMC_mean, scale=m_SMC_sigma).rvs(N_s)
    k += 1 ; np.random.seed(k) ; c_SMC = truncnorm( -clip_sigma, clip_sigma, loc=c_SMC_mean, scale=c_SMC_sigma).rvs(N_s)

    for s in range (N_s):
        
        masses = []
        positions = []
        concentrations = []
        velocities = []
    
        if 'MW' in galaxies:
            
            pos_MW = [0.,0.,0.]
            vel_MW = [0.,0.,0.]
            masses.append(m_MW[s]); positions.append(pos_MW); velocities.append(vel_MW); concentrations.append(c_MW[s])
    
        if 'M31' in galaxies:
            pos_M31, vel_M31 = get_galaxy_coordinates('M31', dmod_M31[s], pm_ra_cosdec_M31[s], pm_dec_M31[s], vr_M31[s])        
            masses.append( m_M31[s]); positions.append(pos_M31); velocities.append(vel_M31); concentrations.append(c_M31[s])
                                                                                                                                                
        if 'LMC' in galaxies:
    
            pos_LMC, vel_LMC = get_galaxy_coordinates('LMC', dmod_LMC[s], pm_ra_cosdec_LMC[s], pm_dec_LMC[s], vr_LMC[s])
            masses.append( m_LMC[s]); positions.append(pos_LMC); velocities.append(vel_LMC); concentrations.append(c_LMC[s])
        
        if 'M33' in galaxies:
            
            pos_M33, vel_M33 = get_galaxy_coordinates('M33', dmod_M33[s], pm_ra_cosdec_M33[s], pm_dec_M33[s], vr_M33[s])
            masses.append( m_M33[s]); positions.append(pos_M33); velocities.append(vel_M33); concentrations.append(c_M33[s])

        if 'SMC' in galaxies:
            
            pos_SMC, vel_SMC = get_galaxy_coordinates('SMC', dmod_SMC[s], pm_ra_cosdec_SMC[s], pm_dec_SMC[s], vr_SMC[s])
            masses.append( m_SMC[s]); positions.append(pos_SMC); velocities.append(vel_SMC); concentrations.append(c_SMC[s])
    
        ICs['masses'].append(masses)
        ICs['positions'].append(positions)
        ICs['concentrations'].append(concentrations)
        ICs['velocities'].append(velocities)
    
    print ("galaxies:", galaxies)

    # save the observables to a file

    if save_observables == True:
        np.savez(orbits_dir+'/observables_file'+suffix, N_s = N_s, galaxies = galaxies,
                 m_MW = m_MW, c_MW = c_MW,
                 dmod_M31 = dmod_M31, pm_ra_cosdec_M31 = pm_ra_cosdec_M31, pm_dec_M31 = pm_dec_M31, vr_M31 = vr_M31, m_M31 = m_M31, c_M31 = c_M31,
                 dmod_M33 = dmod_M33, pm_ra_cosdec_M33 = pm_ra_cosdec_M33, pm_dec_M33 = pm_dec_M33, vr_M33 = vr_M33, m_M33 = m_M33, c_M33 = c_M33,
                 dmod_LMC = dmod_LMC, pm_ra_cosdec_LMC = pm_ra_cosdec_LMC, pm_dec_LMC = pm_dec_LMC, vr_LMC = vr_LMC, m_LMC = m_LMC, c_LMC = c_LMC,
                 dmod_SMC = dmod_SMC, pm_ra_cosdec_SMC = pm_ra_cosdec_SMC, pm_dec_SMC = pm_dec_SMC, vr_SMC = vr_SMC, m_SMC = m_SMC, c_SMC = c_SMC
                )

    return (ICs)

# ---- notebook cell [16] ----
def getAcc(pos, mass):
    """
    Calculate the pairwise acceleration on all galaxies due to Newton's Law 
    """
    # positions
    x = pos[:,0:1]
    y = pos[:,1:2]
    z = pos[:,2:3]

    # pairwise distances
    dx = x.T - x
    dy = y.T - y
    dz = z.T - z
    
    # pairwise 1/r^3, including softening 
    inv_r3 = (dx**2 + dy**2 + dz**2 + softening**2)
    inv_r3[inv_r3>0] = inv_r3[inv_r3>0]**(-1.5)

    # accelerations
    ax = G * (dx * inv_r3) @ mass
    ay = G * (dy * inv_r3) @ mass
    az = G * (dz * inv_r3) @ mass

    a = np.vstack((ax,ay,az)).T

    return a

# ---- notebook cell [17] ----
def eigenvectors_orbit(v, x):
    """
    Computes the rotation matrix with the following eigenvectors:
    1: in the orbital plane, along the axis of separation (and the radial velocity)
    2: in the orbital plane, in the direction of the transverse velocity (cross of v and x)
    3: orthogonal to the orbital plane (cross of 1 and 2)
    """
    
    first = x / np.linalg.norm(x) 
    second = np.cross(v, x)
    second = second / np.linalg.norm(second) 
    third = np.cross(first, second)
    third = third / np.linalg.norm(third)

    return np.array([first, second, third])

# ---- notebook cell [18] ----
def density_NFW( r, m_200, c, r_s):
	"""Computes the physical NFW density at distance r from the halo centre."""
	return m_200 / (4.*np.pi * g_NFW(c) * r * (r+r_s)*(r+r_s) )

# ---- notebook cell [19] ----
def g_NFW(x):
	""" Returns ln(1+x) - x/(1+x)."""
	return np.log(1+x) - x/(1.+x)

# ---- notebook cell [20] ----
def getDynamicalFriction_proportional(pos, mass, vel, concentrations, r_s, r_200, vmax):

    """
    Calculate the Dynamical Friction of each pair of galaxies.
    This (proportional) assumes that both the satellites and the host are extended
    and that only the host exerts dynamical friction on the satellite, but in a momentum-conserving manner
    """
    
    N = len(mass)
    
    # i will be the index of the galaxy on which the dynamical friction acts. ("satellite")
    # j will be the index of the galaxy whose halo is causing dynamical friction. ("host")

    # friction is an array that contains the dynamical friction forces in x, y, z,
    # for all N galaxies by all N-1 other galaxies, summed up
    friction = np.zeros((N,3), dtype = 'float')

    for i in range(N):
        for j in range(N): 
            if (i != j) and mass[i] > 0 and mass[j] > 0 and mass[j] > mass[i]:
    
                dr = pos[i] - pos[j]
                r = max(10, np.linalg.norm(dr)) # avoids divergence, but below 10 kpc, a merger should have occured
                
                if r < (r_200[j]): # apply when the satellite is within r200 of the host

                    # relative velocity
                    dv = (vel[i,:] - vel[j,:]) 
                    v = np.linalg.norm(dv) 
                    
                    # density of the host
                    rho = density_NFW(r, mass[j], concentrations[j], r_s[j])

                    # velocity dispersion of the host
                    x = r / r_s[j]
                    sigma_v = vmax[j] * 1.4393 * x**0.354 / (1.+1.1756 * x**0.725)		# 1D halo dispersion from Zentner & Bullock (2003)

                    y = v / (np.sqrt(2.) * sigma_v)    
                    integral = math.erf( y ) - 2.*y / np.sqrt( np.pi ) * np.exp( -y*y )  # the integral of v^2 for a Maxwellian velocity distribution

                    # scale radius of the satellite
                    if r_s[i] > 8.0 :                    # this comes from https://academic.oup.com/mnras/article/461/2/2212/2608460#equ7
                        epsilon = 2.2 * r_s[i] - 14
                    else:
                        epsilon = 0.45 * r_s[i]

                    gamma = r / epsilon

                    fricmag = 4.0 * np.pi * G**2 * math.log(gamma) * mass[i] * rho * integral / (max(v,5))**3 ## minimum of 5 km/s to avoid divergence.

                    friction[i] -= dv * fricmag * mass[j] / (mass[i] + mass[j])
                    friction[j] += dv * fricmag * mass[i] / (mass[i] + mass[j])

    return friction


def getDynamicalFriction_hierarchical(pos, mass, vel, concentrations, r_s, r_200, vmax):

    """
    Calculate the Dynamical Friction of each pair of galaxies.
    This (hierarchical) assumes that both the satellites and the host are extended
    but that only the host (more massive) exerts Dynamical Friction on the satellite.
    """
    
    N = len(mass)
    
    # i will be the index of the galaxy on which the dynamical friction acts. ("satellite")
    # j will be the index of the galaxy whose halo is causing dynamical friction. ("host")

    # friction is an array that contains the dynamical friction forces in x, y, z,
    # for all N galaxies by all N-1 other galaxies, summed up
    friction = np.zeros((N,3), dtype = 'float')

    for i in range(N):
        for j in range(N): 
            if (i != j) and mass[i] > 0 and mass[j] > 0 and mass[j] > mass[i]:
    
                dr = pos[i] - pos[j]
                r = max(10, np.linalg.norm(dr)) # avoids divergence, but below 10 kpc, a merger should have occured
                
                if r < (r_200[j]): # apply when the satellite is within r200 of the host

                    # relative velocity
                    dv = (vel[i,:] - vel[j,:]) 
                    v = np.linalg.norm(dv) 
                    
                    # density of the host
                    rho = density_NFW(r, mass[j], concentrations[j], r_s[j])

                    # velocity dispersion of the host
                    x = r / r_s[j]
                    sigma_v = vmax[j] * 1.4393 * x**0.354 / (1.+1.1756 * x**0.725)		# 1D halo dispersion from Zentner & Bullock (2003)

                    y = v / (np.sqrt(2.) * sigma_v)    
                    integral = math.erf( y ) - 2.*y / np.sqrt( np.pi ) * np.exp( -y*y )  # the integral of v^2 for a Maxwellian velocity distribution

                    # scale radius of the satellite
                    if r_s[i] > 8.0 :                    # this comes from https://academic.oup.com/mnras/article/461/2/2212/2608460#equ7
                        epsilon = 2.2 * r_s[i] - 14
                    else:
                        epsilon = 0.45 * r_s[i]

                    gamma = r / epsilon

                    fricmag = 4.0 * np.pi * G**2 * math.log(gamma) * mass[i] * rho * integral / (max(v,5))**3 ## minimum of 5 km/s to avoid divergence.

                    friction[i] -= dv * fricmag 

    return friction

# ---- notebook cell [22] ----
def IntegrateOrbits(ICs, dynamical_friction):

    """
    Function to integrate orbits, including Dynamical Friction and mergers
    """
    
    orbits = []
    vels = []
    existence = []

    masses =  np.array(ICs['masses'])
    N_s = len(masses)

    for s in tqdm(range (N_s)):
    
        positions = np.array(ICs['positions'][s])
        masses = np.array(ICs['masses'][s])
        velocities = np.array(ICs['velocities'][s])
        concentrations = np.array(ICs['concentrations'][s])
        
        r_s = []
        vmax = []
        N = len(masses)
        
        # calculate properties of the NFW profiles of the halos:
        for i in range(N):
            profile = profile_nfw.NFWProfile(M = masses[i] * 1.e10 * cosmo.h, c = concentrations[i], z = 0.0, mdef = '200c') # this assumes mass in solar masses
  
            this_r_s = profile.par['rs'] / cosmo.h # convert to physical kpc
            this_vmax = profile.Vmax()[0]          # this is physical km/s      
            r_s.append(this_r_s)
            vmax.append(this_vmax)
    
        r_s = np.array(np.ravel(r_s))
        vmax = np.array(np.ravel(vmax))
        r_200 = r_s * concentrations               # this is in physical kpc
        
        # calculate initial gravitational accelerations
        
        acc = getAcc(positions, masses)
    
        match dynamical_friction:
            case 'none':
                fric = np.zeros((N,3), dtype = 'float')
            case 'hierarchical':
                fric = getDynamicalFriction_hierarchical(positions, masses, velocities, concentrations, r_s, r_200, vmax)
            case 'proportional':
                fric = getDynamicalFriction_proportional(positions, masses, velocities, concentrations, r_s, r_200, vmax)
    
        # save particle orbits for plotting trails
        
        pos_save = np.zeros((N,3,Nt+1))
        pos_save[:,:,0] = positions
        
        vel_save = np.zeros((N,3,Nt+1))
        vel_save[:,:,0] = velocities     
    
        acc_save = np.zeros((N,Nt+1))
        fric_save = np.zeros((N,Nt+1))
    
        exists_save = np.ones((N,Nt+1))
        
        t=0
        
        # convert to Center-of-Mass
        
        velocities -= np.mean(np.array([masses]).T * velocities,0) / np.mean([masses])
    
        exists = list(range(N)) # all galaxies exist

        # Loop over time steps
        
        for i in range(Nt):
            # (1/2) kick
            velocities += (acc + fric) * dt /2.0
            # drift
            positions += velocities * dt
        
            # update accelerations
            acc = getAcc( positions, masses)
        
            # calculate dynamical friction
            
            match dynamical_friction:
                case 'none':
                    fric = np.zeros((N,3), dtype = 'float')
                case 'hierarchical':
                    fric = getDynamicalFriction_hierarchical(positions, masses, velocities, concentrations, r_s, r_200, vmax)
                case 'proportional':
                    fric = getDynamicalFriction_proportional(positions, masses, velocities, concentrations, r_s, r_200, vmax)

        
            # (1/2) kick
            velocities += (acc + fric) * dt/2.0
        
            # update time
            t += dt
    
            # check for mergers

            exists_const = exists # the "exists" array is modified during the loop, so for indexing, we make a copy that won't change.
            
            for l in exists_const:
                for m in exists_const:
                    if l > m :
                        if np.linalg.norm(positions[l,:]-positions[m,:], axis=0) < merger_threshold :
        
                            if masses[l] > masses[m] :
                                remove = m
                                keep = l
                            else:
                                remove = l
                                keep = m
                                
                            if remove in exists: # Otherwise, "remove" already merged with another halo in the same time step.
                                exists.remove(remove)
        
                                positions[keep] = (masses[keep] * positions[keep] + masses[remove] * positions[remove] ) / (masses[keep] + masses[remove] )
                                velocities[keep] = (masses[keep] * velocities[keep] + masses[remove] * velocities[remove] ) / (masses[keep] + masses[remove] )
        
                                masses[keep] = masses[keep]+masses[remove]
                                masses[remove] = 0
                                exists_save[remove,i:-1] = 0
                                pos_save[remove,:,i:-1] = np.ones((3, Nt-i))*-1e10 # this means the rest of the orbit won't be plotted
                                vel_save[remove,:,i:-1] = np.ones((3, Nt-i))*-1e10 
    
            # save positions for plotting trail
            pos_save[exists,:,i+1] = positions[exists,:] 
            vel_save[exists,:,i+1] = velocities[exists,:]
    
        orbits.append(pos_save)
        vels.append(vel_save)
        existence.append(exists_save)
    
    orbits = np.stack(orbits)
    vels = np.stack(vels)
    existence = np.stack(existence)

    return (orbits, vels, existence)


# ---- notebook cell [23] ----
def calculate_mergers(galaxies, orbits, existence, N_s):

    """
    Calculate the times of mergers and the minimum distances.
    """

    # get the indexes of the LMc and M33:
    idx_LMC, idx_M33, idx_SMC = indexes(galaxies)

    # we calculate the following distances:
    
    d_M31_MW = np.linalg.norm(orbits[:,1,:,:] - orbits[:,0,:,:],axis=1)   
    
    if 'LMC' in galaxies:
        d_LMC_MW = np.linalg.norm(orbits[:,idx_LMC,:,:] - orbits[:,0,:,:],axis=1)
    if 'M33' in galaxies:
        d_M33_MW = np.linalg.norm(orbits[:,idx_M33,:,:] - orbits[:,0,:,:],axis=1)
        d_M33_M31 = np.linalg.norm(orbits[:,idx_M33,:,:] - orbits[:,1,:,:],axis=1)
        
    # Find the merger index. Also set the distances to -1 after the merger of one of the pairs:
    dmin_M31_MW_array = np.ones(N_s) * 800.    # minimum of the distance
    t_m_M31_MW_array = np.ones(N_s) * 11.      # time of merger [default = 11]
    idx_merger_M31_MW = np.ones(N_s, dtype=int) * -1

    dmin_LMC_MW_array = np.ones(N_s) * 800.    # minimum of the distance
    t_m_LMC_MW_array = np.ones(N_s) * 11.      # time of merger [default = 11]
    idx_merger_LMC_MW = np.ones(N_s, dtype=int) * -1

    dmin_M33_M31_array = np.ones(N_s) * 800.     # minimum of the distance
    t_m_M33_M31_array = np.ones(N_s) * 11.      # time of merger [default = 11]    
    idx_merger_M33_M31 = np.ones(N_s, dtype=int) * -1

    for s in range (N_s):
        
        # M31 - MW    
        merged = np.where((existence[s,1,:] == 0) | (existence[s,0,:] == 0) )[0] # either the MW or the M31 no longer exist 
        d_M31_MW[s,merged] = np.ones(len(merged)) * -1. # just for the plotting
    
        dmin_M31_MW_array[s] = np.min(d_M31_MW[s, d_M31_MW[s,:] > 0] )
    
        if len(merged) > 0: # a merger has happened.
            t_m_M31_MW_array[s] = t_all[merged[0]]
            idx_merger_M31_MW[s] = merged[0]        
        
        if 'LMC' in galaxies:
    
            # LMC - MW
            merged = np.where((existence[s,idx_LMC,:] == 0) | (existence[s,0,:] == 0) )[0] # either the LMC or the MW no longer exist 
            d_LMC_MW[s,merged] = np.ones(len(merged)) * -1.
        
            dmin_LMC_MW_array[s] = np.min(d_LMC_MW[s,  d_LMC_MW[s,:] > 0] )
        
            if len(merged) > 0: # a merger has happened.
                t_m_LMC_MW_array[s] = t_all[merged[0]]
                idx_merger_LMC_MW[s] = merged[0]
    
        if 'M33' in galaxies:
    
            # M33 - M31
            merged = np.where((existence[s,idx_M33,:] == 0) | (existence[s,1,:] == 0) )[0] # either M31 or M33 no longer exist
            d_M33_M31[s,merged] = np.ones(len(merged)) * -1.
            dmin_M33_M31_array[s] = np.min(d_M33_M31[s,  d_M33_M31[s,:] > 0] )
            
            if len(merged) > 0: # a merger has happened.
                t_m_M33_M31_array[s] = t_all[merged[0]]
                idx_merger_M33_M31[s] = merged[0] 

    return (dmin_M31_MW_array, t_m_M31_MW_array, idx_merger_M31_MW,
            dmin_LMC_MW_array, t_m_LMC_MW_array, idx_merger_LMC_MW,
            dmin_M33_M31_array, t_m_M33_M31_array, idx_merger_M33_M31)

# ---- notebook cell [26] ----
def compute_and_save():
    """
    Function to generate ICs, integrate orbits, and save the outputs to files, for globally defined sets of parameters.
    """
    
    for galaxies in galaxies_sets:
        for variant in variants:
            for dynamical_friction in dynamical_frictions:
                for clip_sigma in clip_sigmas:
                    
                    suffix = print_suffix(galaxies, variant, dynamical_friction, clip_sigma, merger_threshold, softening,  N_s)
                    print ("suffix:", suffix)
    
    # Define the parameters
                    parameters = DefineParameters(variant, galaxies)
    
    # create the ICs
                    ICs = CreateICs(galaxies, parameters, clip_sigma, N_s, suffix)
    
    # Integrate the orbit
                    orbits, vels, existence = IntegrateOrbits(ICs, dynamical_friction)
    
    # save to a file
                    if save_orbits == True:
                        np.savez(orbits_dir+'/orbit_file'+suffix, N_s = N_s,
                                 variant=variant, galaxies = galaxies, dynamical_friction=dynamical_friction,
                                 ICs = ICs, orbits=orbits, vels=vels, existence=existence)
    
    # calcuate the mergers
                    dmin_M31_MW_array, t_m_M31_MW_array, idx_merger_M31_MW, \
                    dmin_LMC_MW_array, t_m_LMC_MW_array, idx_merger_LMC_MW, \
                    dmin_M33_M31_array, t_m_M33_M31_array, idx_merger_M33_M31 \
                    = calculate_mergers(galaxies, orbits, existence, N_s)
    
    # save the summary data
                    np.savez(orbits_dir+'/summary_file'+suffix, N_s = N_s,
                             variant=variant, galaxies = galaxies, dynamical_friction=dynamical_friction, 
                             dmin_M31_MW_array=dmin_M31_MW_array, 
                             t_m_M31_MW_array=t_m_M31_MW_array, idx_merger_M31_MW=idx_merger_M31_MW, 
                             dmin_LMC_MW_array=dmin_LMC_MW_array, 
                             t_m_LMC_MW_array=t_m_LMC_MW_array, idx_merger_LMC_MW=idx_merger_LMC_MW, 
                             dmin_M33_M31_array=dmin_M33_M31_array, 
                             t_m_M33_M31_array=t_m_M33_M31_array, idx_merger_M33_M31=idx_merger_M33_M31)
                    
    return 0

# ---- notebook cell [27] ----
def print_galaxies(galaxies):
    """
    string containing all the galaxy names
    """
    galaxies_str = []
    N = len(galaxies)
    galaxies_str = galaxies[0]
    
    for i in range (1,N-1):
        galaxies_str +=', '+galaxies[i]

    galaxies_str +=' & '+galaxies[-1]

    return galaxies_str


def print_suffix(galaxies, variant, dynamical_friction, clip_sigma, merger_threshold, softening, N_s):
    """ 
    suffix for filenames
    """
    suffix=str('_gx')
    N = len(galaxies)
    for i in range (N):
        suffix +='-'+galaxies[i]
    
    suffix +='_Ns-'+str(N_s)+'_'+variant+'_DF-'+dynamical_friction
    if clip_sigma < 20.:
        suffix +='_clip-'+str(clip_sigma)

    suffix +='_soft-'+str(int(softening))
    suffix +='_merge-'+str(int(merger_threshold))
    
    return suffix


# ---- notebook cell [28] ----
def read_orbit_data(galaxies, variant, dynamical_friction, clip_sigma, merger_threshold, softening, N_s):
    """
    Read the saved orbit data back
    """

    suffix = print_suffix(galaxies, variant, dynamical_friction, clip_sigma, merger_threshold, softening, N_s)

    print ("reading ", orbits_dir+'/orbit_file'+suffix+'.npz')
    data = np.load(orbits_dir+'/orbit_file'+suffix+'.npz')

    return data

def read_summary_data(galaxies, variant, dynamical_friction, clip_sigma, merger_threshold, softening, N_s):
    """
    Read the saved summary data back
    """

    suffix = print_suffix(galaxies, variant, dynamical_friction, clip_sigma, merger_threshold, softening, N_s)

    print ("reading ", orbits_dir+'/summary_file'+suffix+'.npz')
    data = np.load(orbits_dir+'/summary_file'+suffix+'.npz', allow_pickle=True)

    return data

def read_observables_data(galaxies, variant, dynamical_friction, clip_sigma, merger_threshold, softening, N_s):
    """
    Read the saved observables data back
    """

    suffix = print_suffix(galaxies, variant, dynamical_friction, clip_sigma, merger_threshold, softening, N_s)

    print ("reading ", orbits_dir+'/observables_file'+suffix+'.npz')
    data = np.load(orbits_dir+'/observables_file'+suffix+'.npz', allow_pickle=True)

    return data
