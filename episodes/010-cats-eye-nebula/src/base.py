from pathlib import Path
import numpy as np,json,hashlib,os,sys,csv,time,zlib
root=Path(__file__).resolve().parents[1]
hyd=root/'gas'
out=root/'analysis'; maps=root/'maps';data=root/'data';fields=root/'fields';mov=root/'movies'

def digest(p):
 with open(p,'rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(p):return json.loads(Path(p).read_text())
def dump(p,z):Path(p).write_text(json.dumps(z,indent=2,allow_nan=False,default=lambda t:t.tolist()if hasattr(t,'tolist')else str(t))+'\n')
def rows(name,r):
 with (out/(name+'.csv')).open('w',newline='')as f:
  a=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in r for k in row)));a.writeheader();a.writerows(r)
pc=3.08567758149e18;asec=206264.806;mp=1.67262192369e-24;kB=1.380649e-16;dist=1310.;sysvel=-65.
labs=['Ha','O3','N2'];filters=['F656N','F502N','F658N']
cases={'B2':'E','B0':'B'}
class Grid:
 def __init__(self,key='B2'):
  self.key=key;self.c=cases[key];self.k=96;self.m=44
  F=np.loadtxt(root/'config'/(key+'-faces.csv'),delimiter=',',skiprows=1)
  self.n=len(F);self.R=np.r_[F[:,0],F[-1,1]];self.r=F[:,3];self.shape=(96,44,self.n)
  a=np.linspace(0,np.pi,45);self.T=a+.145*np.sin(2*a)+.041*np.sin(4*a)+.007*np.sin(6*a)
  self.t=np.diff(np.sin(self.T)-self.T*np.cos(self.T))/-np.diff(np.cos(self.T))
  self.p=(np.arange(96)+.5)*np.pi/48; self.w=-np.diff(np.cos(self.T))*np.pi/48
  self.dv=np.diff(self.R**3)/3;self.vol=self.w[:,None]*self.dv*1e51
  assert abs(self.vol.sum()*96/(4*np.pi/3*(1.6**3-.112**3)*1e51)-1)<1e-14
 def load(self,s):
  assert s%4==0
  f=hyd/self.key/('s%03d.z'%(s//4))
  packed=f.read_bytes()
  ref=read(root/'config/hydro.json')[self.key]['snapshots'][str(s)]
  if hashlib.sha256(packed).hexdigest()!=ref:
   # Fresh reproduction on a different architecture must be explicitly identified.
   if os.getenv('LOCAL_REPLAY')!='1':raise ValueError(f'Unmatched snapshot {f}')
   print('Using non-reference local gas',f)
  x=np.frombuffer(zlib.decompress(packed),'u1').reshape(9,4,*self.shape).transpose(2,3,4,0,1).copy().view('<f4').reshape(*self.shape,9).transpose(3,0,1,2).astype(float)
  assert np.isfinite(x).all()and min(x[0].min(),x[4].min())>0
  return x
 def variables(self,x):
  nH=1e-20*x[0]/(1.4*mp)
  T=1.4/2.2*mp*1.e14/kB*x[4]/x[0]
  return nH,T,x[1:4]*100./x[0],x[5:]/x[0]
def view(i=35,pa=22):
 a,b=np.radians([i,pa]);z=np.array([np.sin(b)*np.cos(a),np.cos(b)*np.cos(a),-np.sin(a)])
 x=np.array([np.cos(b),-np.sin(b),0.]);R=np.stack([x,np.cross(z,x),z],axis=1)
 assert abs(np.linalg.det(R)-1)<1.e-12
 return R
