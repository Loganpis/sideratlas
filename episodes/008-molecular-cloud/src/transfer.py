"""The approved M4 projection and 32-slab transfer, retaining only the imaging channels."""
from functools import lru_cache
import numpy as np
from scipy.ndimage import map_coordinates
from schedule import STAGE
from snapshots import state,DT
from model import F,MS,PC,IR,EXT,stellar_bands,quantities,halpha_weights,dump
from project import xyz,project_layer,stellar_image

def transfer(d,s,width,line=False):
    height=width*16//9
    pixel=15./width
    p=xyz(d['p'],'A');sp=xyz(s['p'],'A');h=d['h']
    if line:
        weights=np.column_stack((d['m']*d['dust'],halpha_weights(d)))
        opacity=(EXT[0],)
    else:
        weights=np.ascontiguousarray(quantities(d,False)[:,[1,7,8]])
        opacity=IR
    levels=np.maximum(0,np.ceil(np.log2(np.maximum(h/(8*pixel),1)))).astype('int8')
    sel=np.flatnonzero((abs(p[:,0])<7.5+1.5*h+pixel*3)&(abs(p[:,1])<pixel*height/2+1.5*h+pixel*3))
    edges=np.r_[-100,-48,-28,np.linspace(-14,14,33),28,48,100]
    bins=np.searchsorted(edges,p[sel,2],side='right')-1
    order=np.argsort(bins,kind='stable');sel=sel[order];bounds=np.searchsorted(bins[order],np.arange(len(edges)))
    dustcol=np.zeros((height,width),F)
    emit=[np.zeros_like(dustcol) for k in opacity]
    intrinsic=np.zeros_like(dustcol) if line else None
    sx=sp[:,0]/pixel+width/2-.5;sy=-sp[:,1]/pixel+height/2-.5
    visible=(sx>=0)&(sx<width-1)&(sy>=0)&(sy<height-1);starcol=np.zeros(len(sp))
    for iz in range(len(edges)-2,-1,-1):
        ii=sel[bounds[iz]:bounds[iz+1]]
        si=np.flatnonzero(visible&(sp[:,2]>=edges[iz])&(sp[:,2]<edges[iz+1]))
        if not len(ii) and (line or not len(si)):continue
        layer=project_layer(p,h,weights,ii,width,height,pixel,levels)
        fg=dustcol*(MS/PC**2);dust=layer[:,:,0]*F(MS/PC**2)
        for k,op in enumerate(opacity):
            tau=dust*F(op);mix=np.ones_like(tau)
            np.divide(-np.expm1(-tau),tau,out=mix,where=tau>0)
            emit[k]+=layer[:,:,1+k]*np.exp(-fg*F(op))*mix
        if line:
            intrinsic+=layer[:,:,1]
        elif len(si):
            coords=np.array([sy[si],sx[si]])
            frac=(edges[iz+1]-sp[si,2])/(edges[iz+1]-edges[iz])
            starcol[si]=map_coordinates(fg,coords,order=1)+frac*map_coordinates(dust,coords,order=1)
        dustcol+=layer[:,:,0]
    if line:
        factor=1e33/(4*np.pi*PC**2)
        return intrinsic*factor,emit[0]*factor
    atten=stellar_bands(s)*np.exp(-starcol[:,None]*EXT[None,1:])
    return dict(f160=emit[0],f250=emit[1],star=stellar_image(sx,sy,visible,atten,width,height,pixel),
                attenuated=atten,visible=visible,stxy=np.stack((sx,sy),axis=1),pixel=pixel)

@lru_cache(maxsize=3)
def actual_line(epoch,width):
    base=STAGE/'lines'/f'{width}-{epoch}'
    out=base.with_suffix('.npy')
    if not out.is_file():
        d,s,t,_=state(epoch,False,for_line=True)
        assert abs(t-epoch*DT)<1e-8
        intrinsic,image=transfer(d,s,width,True)
        assert np.all(np.isfinite(image)) and image.min()>=0
        if width==270:
            np.save(str(base)+'-intrinsic.npy',intrinsic)
        dump(base.with_suffix('.json'),dict(epoch=epoch,age_Myr=t,aperture_intrinsic=float(intrinsic.sum(dtype='d')*(15/width)**2),
            aperture_attenuated=float(image.sum(dtype='d')*(15/width)**2),threshold_pixels=int((image>1e-6).sum())))
        tmp=base.with_suffix('.part.npy');np.save(tmp,image);tmp.replace(out)
    return np.load(out,mmap_mode='r')
