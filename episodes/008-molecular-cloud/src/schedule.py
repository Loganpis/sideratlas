from model import CFG,WORK
import numpy as np
from scipy.interpolate import PPoly
from snapshots import DT
STAGE=WORK
r=CFG['clock']
clock=PPoly(np.array(r['coefficients_descending_local']).T,r['playback_s'])
TIMES=clock(32*np.arange(960)/959)
EPOCH=TIMES/DT
EPOCH[0],EPOCH[-1]=200,4050
ANCHORS=CFG['gas_anchors']
POLICY={int(k):v for k,v in CFG['local_measured_field_policies'].items()}
LINES=CFG['source_epochs']

def bracket(grid,x):
    p=max(0,min(len(grid)-2,np.searchsorted(grid,x+1e-8,side='right')-1))
    return grid[p],grid[p+1]

def line_pair(x):
    if x>=LINES[-1]-1e-8:return LINES[-1],LINES[-1],0.
    a,b=bracket(LINES,x)
    u=np.clip(((x-a)/(b-a)-.60)/.40,0.,1.)
    return a,b,float(u*u*(3-2*u))

def frames_between(lo,hi,first,last):
    return np.flatnonzero((EPOCH>=lo-1e-8)&((EPOCH<hi-1e-8)|((hi==4050)&(EPOCH<=hi+1e-8)))&
                          (np.arange(960)>=first)&(np.arange(960)<=last)).tolist()

def required(lo,hi,indices,blend):
    need={lo:'tracked',hi:'tracked'}
    for j in indices:
        x=EPOCH[j];a,b,w=line_pair(x)
        for n in ([a,b] if blend else [a]):
            if n not in need or need[n]=='inventory':need[n]='line'
        if x>=760:
            n=max(200,min(4040,int(np.floor((x+1e-8)/10))*10))
            need.setdefault(n,'inventory');need.setdefault(n+10,'inventory')
    return {n:('tracked' if n in ANCHORS else role) for n,role in need.items()}

def segments(first,last):
    for lo,hi in zip(ANCHORS,ANCHORS[1:]):
        js=frames_between(lo,hi,first,last)
        if js:yield lo,hi,js
