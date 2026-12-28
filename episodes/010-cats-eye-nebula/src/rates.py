"""Standard low-temperature atomic emissivities. No ionic abundances supplied by PyNeb."""
from base import *
def generate():
 import pyneb as pn
 h=pn.RecAtom('H',1);o=pn.Atom('O',3);n=pn.Atom('N',2)
 T=np.geomspace(1000,30000,112);d=np.geomspace(1,1e6,100)
 result=dict(T=T,ne=d)
 meta=dict(pyneb=pn.__version__,recombination=h.recFitsFile,lines={})
 result['Ha']=h.getEmissivity(T,d,label='3_2')
 for ion,label,w in [(o,'O3',5007),(n,'N2',6584)]:
  result[label]=ion.getEmissivity(T,d,wave=w)
  upper=ion.getTransition(w)[0]
  meta['lines'][label]=dict(atom=ion.atomFile,collisions=ion.collFile,upper=upper,critical_8000=ion.getCritDensity(8000,level=upper),critical_10000=ion.getCritDensity(10000,level=upper))
 assert all(np.isfinite(result[k]).all()and result[k].min()>0 for k in labs)
 np.savez_compressed(data/'coefficients.npz',**result)
 meta['control_8000K_5000cm3']=[h.getEmissivity(8000,5000,label='3_2'),o.getEmissivity(8000,5000,wave=5007),n.getEmissivity(8000,5000,wave=6584)]
 dump(data/'coefficients.json',meta);print(meta)
if __name__=='__main__':generate()
