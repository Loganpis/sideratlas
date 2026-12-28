from base import *
from functools import lru_cache
from lines import solve
pix=.045539
cache=root/'cache'
Mesh=Grid
def weights(g,a):
 x=(g.R**3/3)[:,None];y=(a.R**3/3)[None,:]
 W=np.maximum(0,np.minimum(x[1:],y[:,1:])-np.maximum(x[:-1],y[:,:-1]))/g.dv[:,None]
 W[W<1e-12]=0;W/=W.sum(1,keepdims=True)
 assert np.allclose(g.dv@W,a.dv,rtol=1.e-12,atol=1.e-17)
 return W
def pressure(u):
 return (u[4]-.5*(u[1:4]**2).sum(0)/u[0])*2/3
def conservative(x):
 y=x.copy();y[4]=1.5*x[4]+.5*(x[1:4]**2).sum(0)/x[0];return y
