from compute import *
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import gaussian_filter
from PIL import Image,ImageDraw,ImageFont
import importlib.util
fontpath=Path(importlib.util.find_spec('matplotlib').origin).parent/'mpl-data'/'fonts/ttf'
@lru_cache(None)
def font(size,f):
    return ImageFont.truetype(str(fontpath/{'r':'DejaVuSans.ttf','b':'DejaVuSans-Bold.ttf','s':'DejaVuSerif.ttf','m':'DejaVuSansMono.ttf'}[f]),size)
story=[[0,0],[64,20],[134,48],[172,80],[202,112],[249,144],[314,180],[391,232],[432,264],[480,288],[528,304],[565,324],[618,372],[657,408],[709,448],[760,496],[819,544],[879,588],[959,640]]
physical=PchipInterpolator(*np.array(story).T)
@lru_cache(1)
def title():
 a=Image.new('RGBA',(1080,1920));d=ImageDraw.Draw(a)
 def label(x,y,z,sz,align):
  d.text((x,y),z,anchor=align,fill='#f7f5f2',font=font(sz,'s'),stroke_width=1,stroke_fill='#0a0a0a')
 label(83,280,'@sideratlas',36,'lm');label(997,280,'NO.010',31,'rm')
 label(540,361,'THE CAT’S EYE NEBULA',70,'mm')
 return a
def state(i):
 t=float(np.clip(physical(i),0,640));s=4*min(159,int(t//4));w=(t-s)*.25
 return (1-w)*fetch(s)+w*fetch(s+4)
import ctypes as ct
from functools import lru_cache
NP=521;dp=pix*.75;FWHM=.074;stride=.62
class Fine:
 def __init__(self):
  self.g=grids()[1];g=self.g
  name=cache/f'fine-{NP}-{dp}-{stride}'
  self.f=Path(str(name)+'.table');ix=Path(str(name)+'.idx')
  lib=ct.CDLL(str(cache/'refine.so'))
  if not(ix.is_file()and self.f.is_file()):
   a=np.zeros(np.prod(g.shape)+1,dtype='i')
   v=np.ascontiguousarray(view(35));r=np.ascontiguousarray(g.R);t=np.ascontiguousarray(g.t)
   status=lib.build(os.fsencode(self.f),NP,g.n,ct.c_double(1e17*asec/(dist*pc*dp)),ct.c_double(stride),*[ct.c_void_p(z.ctypes.data)for z in [t,r,v,a]])
   assert status==0,status
   a.tofile(ix)
  self.idx=np.fromfile(ix,'i')
  assert self.f.stat().st_size==8*self.idx[-1]and np.all(np.diff(self.idx)>0)
  self.tab=np.memmap(self.f,dtype=[('idx','i'),('w','f')],mode='r')
  self.apply=lib.apply4;self.apply.restype=None
 def cast(self,a,angle=0,blur=True):
  t=(angle/360*96)%96
  arr=np.ascontiguousarray(np.moveaxis(a,0,-1),dtype='f')
  y=np.zeros((NP,NP,4),dtype='f')
  self.apply(np.prod(self.g.shape).item(),self.g.n*44,*[ct.c_void_p(v.ctypes.data)for v in [self.idx,self.tab,arr,y]],int(t),ct.c_float(t-int(t)))
  l=y.transpose(2,0,1)*(pix/dp)**2
  if blur:return gaussian_filter(l,(0,FWHM/(2.35482*dp),FWHM/(2.35482*dp)),mode='constant')
  return l
