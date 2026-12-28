from graph import *
@lru_cache(1)
def grids():
 a,b=Mesh('B0'),Mesh('B2')
 return a,b,weights(b,a)
def reconstruct(s,early=False):
 a,g,R=grids()
 if s>=288 and not early:return g.load(s)
 x=a.load(s);u=conservative(x);v=u@R.T
 v[4]=pressure(v)
 assert np.min(v[4])>0
 return v
def snapshot(s,early=False):
 g=grids()[1];x=reconstruct(s,early);n,T,vel,t=g.variables(x)
 J,y,d=solve(g,x)
 assert max(d['extrapolated_density'])<1e-5
 if T.min()<1000:
  # Retain exactly the accepted coefficient table and its clipped endpoint.
  fraction=(J*g.vol*(T<1000)).sum((1,2,3))/d['L_erg_s']
  assert s==260 and (T<1000).sum()==2 and max(fraction)<5e-12
  dump(out/'cold-cells.json',dict(year=s,n=(T<1000).sum(),min_T=T.min(),fraction=fraction))
 hot=x[4]*100*(T>2e5) # nPa in the previously defined hot phase
 lum=np.sum(J*g.vol,axis=(1,2,3))
 # integrated luminosity per cell converted to surface brightness after projection
 a=np.empty((4,*g.shape),dtype='f')
 a[:3]=J*g.vol/(4*np.pi*(dist*pc*pix)**2)
 a[3]=hot*g.vol/(1.e16*(dist*pc*pix/asec)**2)
 stats=dict(s=int(s),early=early,lum=lum,escaped=d['f_escape'],closure=d['closure'],max_density_extrap=max(d['extrapolated_density']),T=[T.min(),T.max()],hot_volume=(g.vol*(T>2e5)).sum(),hot_Pmax=hot.max(),hot_area=a[3].sum(dtype='d')*pix**2,jet_mass=(x[6]*g.vol).sum()*1e-20/1.98847e33,superwind_mass=(x[7]*g.vol).sum()*1e-20/1.98847e33,post_mass=(x[8]*g.vol).sum()*1e-20/1.98847e33)
 return a,stats
