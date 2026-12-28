"""STARFORGE. Coordinates in pc, velocities in pc/Myr, gas masses in solar masses."""
from pathlib import Path
import json
import numpy as np
import h5py
from scipy.interpolate import RegularGridInterpolator
ROOT=Path(__file__).resolve().parents[1]
import os
DATA=Path(os.environ.get('STARFORGE_DATA',ROOT/'data'))
WORK=ROOT/'work'
OUT=ROOT/'results'
PC=3.08567758149e18
MS=1.98847e33
MYR=31557600.e6
MH=1.6735575e-24
LS=3.828e33
RS=6.957e10
HP=6.62607015e-27
C=2.99792458e10
KB=1.380649e-16
F=np.float32

ATOMIC=ROOT.parent/'006-planetary-nebula/data/atomic/pyneb-v3.npz'
CFG=json.loads((ROOT/'config/production.json').read_text())
IR=np.array(CFG['dust_absorption_cm2_g'])
EXT=np.array(CFG['optical_extinction_cm2_g'])
def dump(path,value):
    Path(path).write_text(json.dumps(value,indent=2,allow_nan=False,default=lambda v:v.tolist())+'\n')

def halpha_weights(d):
    """Integrated case-B Hα in units of 10^33 erg/s per gas element."""
    m=d['m']
    nh=d['rho']*d['X']*F(1e-24/MH)
    np_=nh*d['xp']; ne=nh*d['xe']; T=d['T']
    valid=(T>=5000)&(T<=25000)&(ne>=.001)&(ne<=1e8)&(np_>0)
    coeff=np.zeros(len(m),F)
    with np.load(ATOMIC) as a:
        lookup=RegularGridInterpolator((np.log(a['T']),np.log(a['ne'])),np.log(a['ha']))
        # Single-precision logarithms of eligible boundary values can round outside
        # the double-precision table. Clamp only after the physical-domain mask.
        query=np.column_stack((np.log(T[valid]),np.log(ne[valid]))).astype('d')
        for axis,grid in enumerate(lookup.grid):
            np.clip(query[:,axis],grid[0],grid[-1],out=query[:,axis])
        coeff[valid]=np.exp(lookup(query))
    volume33=m.astype('d')/d['rho']*(MS/1e9)
    # emissivity integrated over the cell, in 10^33 erg/s
    return (coeff*ne*np_*volume33).astype(F)

def quantities(d, include_halpha=True):
    """Columns carry extensive weights. Surface units are applied after projection."""
    m=d['m']; md=m*d['dust']
    nh=d['rho']*d['X']*F(1e-24/MH)
    ha=halpha_weights(d) if include_halpha else 0.
    weights=np.empty((len(m),9),F)
    weights[:,0]=m
    weights[:,1]=md
    weights[:,2]=md*d['Td']
    weights[:,3]=m*(nh>=1000)
    weights[:,4]=m*d['X']*d['xp']
    weights[:,5]=m*d['uv']
    weights[:,6]=ha
    for j,lam in enumerate((160.,250.)):
        nu=C/(lam*1e-4)
        B=2*HP*nu**3/C**2 / np.expm1(np.clip(HP*nu/(KB*np.maximum(d['Td'].astype(float),.01)),1e-6,700))
        weights[:,7+j]=md*(IR[j]*B*1e17*MS/PC**2) # MJy/sr times pc²
    return weights

def stellar_bands(s):
    # Monochromatic rectangular-band approximation, common 80 nm width
    T=5772*np.maximum(s['L'],0)**.25/np.sqrt(np.maximum(s['R'],1e-12))
    wave=np.array([650.,550.,450.])*1e-7
    surf=2*HP*C*C/wave**5/np.expm1(np.clip(HP*C/(KB*wave*np.maximum(T[:,None],1)),0.001,700))
    return 4*np.pi**2*(s['R'][:,None]*RS)**2*surf*80e-7/1e33
