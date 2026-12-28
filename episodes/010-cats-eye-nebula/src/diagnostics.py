"""Measure the accepted year-640 endpoint on native solid angles."""
from hydro import Grid,Tu,np

def val(field,i):
    return np.take_along_axis(field,i[...,None],axis=-1)[...,0]

def endpoint():
    g=Grid('B2')
    d,m,mt,mp,P,old,J,S,new=g.load(640)
    v=100*m/d
    T=P*Tu/d
    sound=100*np.sqrt(5*P/(3*d))
    free=(v>400)&(v>sound)&((old+J+S)/d<.1)&(T<2e5)&(new/d>.9)
    n=np.logical_and.accumulate(free,axis=-1).sum(-1)
    hot=T>2e5
    i=np.argmax(hot,axis=-1)
    j=np.argmax((np.arange(g.n)>i[...,None])&~hot,axis=-1)
    zone=hot&(np.arange(g.n)<j[...,None])
    # All endpoint rays in the reference calculation have a resolved transition.
    assert (n>=3).all() and (i<=n+3).all() and (j>i+2).all()
    a=n-1
    b=np.maximum(i+2,n+1)
    assert (b<j).all()
    level=(val(v,a)+val(v,b))*.5
    k=np.arange(g.n-1)
    hit=(k>=a[...,None])&(k<b[...,None])&(v[...,:-1]>level[...,None])&(v[...,1:]<=level[...,None])
    assert hit.any(-1).all()
    h=hit.argmax(-1)
    f=(level-val(v,h))/(val(v,h+1)-val(v,h))
    R=g.r[h]+f*(g.r[h+1]-g.r[h])
    W=np.broadcast_to(g.w,R.shape)
    down=val(T,b).flatten()
    order=np.argsort(down)
    w=W.flatten()[order]
    median=np.interp(.5,(np.cumsum(w)-.5*w)/w.sum(),down[order])
    vol=g.vol*zone
    results=dict(cells=int(np.prod(g.shape)),free_cells=float(np.average(n,weights=W)),
                 mean_radius_cm=float(np.average(R,weights=W))*1e17,
                 downstream_MK=float(median*1e-6),bubble_nPa=float((P*100*vol).sum()/vol.sum()))
    print(results)
    return results

if __name__=='__main__':endpoint()
