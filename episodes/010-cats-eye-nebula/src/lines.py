"""Post-processing only. Atomic fits adapted from No.006."""
from base import *
from scipy.ndimage import map_coordinates
import ctypes as ct
from functools import lru_cache
ROOT=root;KB=kB
EV=1.602176634e-12

def cross_section(z,electrons,energy):
    tab=np.loadtxt(ROOT/'data/atomic/verner-1996-photo.dat')
    row=tab[(tab[:,0]==z)&(tab[:,1]==electrons)][0]
    eth,emax,E0,sig0,ya,P,yw,y0,y1=row[2:]
    E=np.asarray(energy);x=E/E0-y0;y=np.sqrt(x*x+y1*y1)
    sig=sig0*((x-1)**2+yw*yw)*y**(.5*P-5.5)*(1+np.sqrt(y/ya))**(-P)*1e-18
    return np.where((E>=eth)&(E<=emax),sig,0.)

class Radiation:
    def __init__(self,fine=False):

        self.edges=np.array([13.60,18.,24.59,29.60,35.12,47.45,54.42,54.94,77.41,110.,200.,400.])
        if fine:self.edges=np.sort(np.r_[self.edges,(self.edges[1:]+self.edges[:-1])*.5])
        g,w=np.polynomial.legendre.leggauss(12)
        self.E=.5*(self.edges[:-1,None]+self.edges[1:,None])+.5*np.diff(self.edges)[:,None]*g
        self.w=.5*np.diff(self.edges)[:,None]*w
        self.sigma=np.array([cross_section(z,n,self.E) for z,n in [(1,1),(2,2),(2,1),(8,7),(8,6),(7,6),(7,5)]])

    def spectrum(self,star):
        u=self.E*EV/(KB*star['T']);phot=self.E**2*np.exp(-u)/(-np.expm1(-u))
        norm=15*star['L']/np.pi**4/(KB*star['T']/EV)**4/EV
        counts=norm*np.sum(phot*self.w,axis=-1)
        mean=np.sum(phot*self.w*self.E,axis=-1)/np.maximum(np.sum(phot*self.w,axis=-1),1e-200)
        sig=np.sum(self.sigma*phot[None,:,:]*self.w[None,:,:],axis=-1)/np.maximum(np.sum(phot*self.w,axis=-1)[None,:],1e-200)
        return counts,mean,sig
ab=np.array([1.,5.5e-4,2.3e-4])
@lru_cache
def tables():
 d=np.load(data/'coefficients.npz')
 return [np.log(d[k]) for k in labs],np.loadtxt(data/'atomic/pl.dat'),np.loadtxt(data/'atomic/ldr.dat')
def alpha(t):
 _,pl,dr=tables()
 u=[2.59e-13*t**(-.7),4.3e-13*t**(-.672),5.18e-13*(t/4)**(-.7)]
 for z,e in [(8,7),(8,6),(7,6),(7,5)]:
  a,b=pl[(pl[:,0]==z)&(pl[:,1]==e)][0,2:]
  rate=a*t**(-b)
  sel=dr[(dr[:,0]==z)&(dr[:,1]==e)]
  if len(sel):
   assert len(sel)==1
   a,b,c,d,f=sel[0,2:]
   rate+=np.maximum(0,1e-12*(a/t+b+c*t+d*t*t)*t**(-1.5)*np.exp(-f/t))
  u.append(rate)
 return np.ascontiguousarray(u)
def solve(g,x,teff=63000,L=3400,fine=False,Te=None,he_edge=1.):
 n,T,v,lab=g.variables(x)
 if Te is not None:T=np.where(T<=30000,Te,T)
 t=np.clip(T,1000,30000);rc=alpha(t/1e4)
 rad=Radiation(fine);Q,_,sigma=rad.spectrum(dict(T=teff,L=L*3.828e33))
 Q[rad.edges[:-1]>=54.42]*=he_edge
 assert len(Q)<=64
 y=np.zeros((6,*g.shape));esc=np.zeros((96,44,len(Q)))
 f=ct.CDLL(str(root/'cache/physics.so')).ion
 args=[np.diff(g.R)*1e17,np.diff(g.R)/g.dv*1e-34,Q/(4*np.pi),sigma.T,n,T,rc,y,esc]
 args=[np.ascontiguousarray(a,dtype='d') for a in args]
 err=f(g.n,len(Q),*[ct.c_void_p(a.ctypes.data)for a in args])
 h,p,p2,ne,o,nit=y;opt=T<=3e4
 em=ne*n*g.vol
 rec=(((rc[0]*h+.1*(rc[1]*p+rc[2]*p2))*em)*opt).sum()
 lost=(Q[None,None,:]/(4*np.pi)-esc).sum(2)*g.w
 diff=abs(lost.sum()-rec)/rec
 idx=[111*np.log(t/1000)/np.log(30),99*np.log10(np.maximum(1,ne))/6]
 J=np.array([np.exp(map_coordinates(a,idx,order=1,mode='nearest'))*ne*n*fac*fr*opt for a,fac,fr in zip(tables()[0],ab,[h,o,nit])])
 assert np.isfinite(J).all()and J.min()>=0 and err==0 and diff<1e-5,(err,diff)
 tot=lambda j:(j*g.vol).sum(axis=(1,2,3))
 lum=tot(J)
 tau=1./(np.maximum(1e-40,ne)*rc[0]*31557600.)
 d=dict(Teff_K=teff,Lsun=L,Q=Q.sum(),f_escape=1-lost.sum()/Q.sum(),recomb_s=rec,closure=diff,iterations_failed=err,L_erg_s=lum,
   min_Hplus=h[opt].min(),ne_range=[ne[opt].min(),ne[opt].max()],EM_30k=(em*(~opt)).sum()/em.sum(),EM_200k=(em*(T>2e5)).sum()/em.sum(),
   EM_weighted_fractions=[np.average(a[opt],weights=em[opt])for a in (h,p,p2,o,nit)],T_line=tot(J*T)/lum,Hrec_years_line=tot(J*tau)/lum,Hrec_gt352=tot(J*(tau>352))/lum,
   extrapolated_density=tot(J*((ne<1)|(ne>1e6)))/lum)
 return J,y,d
if __name__=='__main__':
 g=Grid();x=g.load(640);J,y,z=solve(g,x);print(z)
