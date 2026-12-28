"""Finite-depth projection of compact, normalized 3D M4 reconstruction kernels."""
from time import perf_counter
import numpy as np
from numba import njit
from scipy.ndimage import gaussian_filter, map_coordinates
from model import *

# Project the compact cubic spline with numerical quadrature; tabulate in r^2/h^2.
q2=np.linspace(0,1,1025)
z,w=np.polynomial.legendre.leggauss(48)
u=(1+z)/2*np.sqrt(1-q2[:,None])
q=np.sqrt(q2[:,None]+u*u)
spline=np.where(q<.5,1-6*q*q+6*q**3,2*(1-q)**3)
LUT=np.ascontiguousarray((spline@w)*np.sqrt(1-q2),dtype=np.float32)
CENTER=np.array([0.,-.55,0.])
# Fixed reference within two degrees of the leading 2990 dense-gas covariance axis.
RIDGE=np.array([.24,-.67,.70])
VIEWS={'A':np.array([.15,-.14,.979]),'B':np.array([.965,.21,.155])}

def camera(view):
    n=VIEWS[view]/np.linalg.norm(VIEWS[view])
    u=RIDGE-n*np.dot(RIDGE,n);u/=np.linalg.norm(u)
    side=np.cross(u,n)
    # Make the projected long axis climb from lower left to upper right.
    angle=np.deg2rad(33)
    return np.array([np.cos(angle)*side+np.sin(angle)*u,-np.sin(angle)*side+np.cos(angle)*u,n],dtype=F)
def xyz(p,view):
    return np.ascontiguousarray((p-CENTER.astype(F))@camera(view).T)

@njit(cache=True)
def splat(points,h,weights,idx,W,H,pixel,scale,lut):
    # One padded coarse pixel around the crop supports interpolation at the edges.
    nx=(W+scale-1)//scale+2; ny=(H+scale-1)//scale+2
    result=np.zeros((ny,nx,weights.shape[1]),np.float32)
    for ii in idx:
        cx=(points[ii,0]/pixel+.5*W)/scale+.5
        cy=(-points[ii,1]/pixel+.5*H)/scale+.5
        rr=(h[ii]/(pixel*scale))**2+1.45**2
        R=np.sqrt(rr)
        x0=int(np.ceil(cx-R));x1=int(np.floor(cx+R));y0=int(np.ceil(cy-R));y1=int(np.floor(cy+R))
        if x1<0 or x0>=nx or y1<0 or y0>=ny: continue
        norm=0.
        for j in range(y0,y1+1):
            for i in range(x0,x1+1):
                v=((i-cx)**2+(j-cy)**2)*1024/rr
                if v>=1024: continue
                k=int(v);norm+=lut[k]+(v-k)*(lut[k+1]-lut[k])
        if norm<=0: continue
        for j in range(max(0,y0),min(ny,y1+1)):
            for i in range(max(0,x0),min(nx,x1+1)):
                v=((i-cx)**2+(j-cy)**2)*1024/rr
                if v>=1024: continue
                k=int(v); factor=(lut[k]+(v-k)*(lut[k+1]-lut[k]))/norm/(pixel*scale)**2
                for c in range(weights.shape[1]):
                    result[j,i,c]+=weights[ii,c]*factor
    return result

@njit(cache=True)
def prolong(out,img,scale):
    for j in range(out.shape[0]):
        y=(j+.5)/scale+.5;j0=int(y); b=y-j0
        for i in range(out.shape[1]):
            x=(i+.5)/scale+.5;i0=int(x);a=x-i0
            for c in range(out.shape[2]):
                out[j,i,c]+=(1-b)*((1-a)*img[j0,i0,c]+a*img[j0,i0+1,c])+b*((1-a)*img[j0+1,i0,c]+a*img[j0+1,i0+1,c])

def project_layer(p,h,weights,indices,W,H,pixel,levels):
    out=np.zeros((H,W,weights.shape[1]),F)
    local=levels[indices]
    for lev in np.unique(local):
        ii=indices[local==lev]; sc=2**int(lev)
        im=splat(p,h,weights,ii,W,H,pixel,sc,LUT)
        if sc==1: out+=im[1:H+1,1:W+1]
        else: prolong(out,im,sc)
    return out

def stellar_image(sx,sy,inside,atten,W,H,pixel):
    sf=np.zeros((H,W,3),F)
    factor=1e33/(4*np.pi*PC**2)
    for i in np.flatnonzero(inside):
        j0=int(sy[i]);i0=int(sx[i]);a=sx[i]-i0;b=sy[i]-j0
        for dj,wy in enumerate((1-b,b)):
            for di,wx in enumerate((1-a,a)):
                sf[j0+dj,i0+di]+=atten[i]*F(wx*wy*factor/pixel**2)
    for k in range(3): sf[:,:,k]=gaussian_filter(sf[:,:,k],max(.6,W/440))
    return sf
