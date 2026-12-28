import numpy as np
def keys(ids):
    if np.max(ids)>=2**32: raise ValueError("Unexpected ID range")
    return np.ascontiguousarray(ids,dtype='>u4').view('V12').ravel()

def unique_pairs(ids1,ids2):
    a,ia,ca=np.unique(keys(ids1),return_index=True,return_counts=True)
    b,ib,cb=np.unique(keys(ids2),return_index=True,return_counts=True)
    _,i,j=np.intersect1d(a[ca==1],b[cb==1],assume_unique=True,return_indices=True)
    return ia[ca==1][i],ib[cb==1][j],int(np.sum(ca[ca>1])),int(np.sum(cb[cb>1]))

def once(A,B,ia,ib,f,dt,box,hermite):
    delta=B['p'][ib]-A['p'][ia];delta-=box*np.rint(delta/box)
    if hermite:
        return A['p'][ia]+f*f*(3-2*f)*delta+dt*(f*(1-f)**2*A['v'][ia]-f*f*(1-f)*B['v'][ib])
    return A['p'][ia]+f*delta

def predict(A,B,ia,ib,f,dt,box,hermite,stars=False,time=None,unpaired=None):
    if unpaired is None:
        left=np.setdiff1d(np.arange(len(A['m'])),ia)
        right=np.setdiff1d(np.arange(len(B['m'])),ib)
    else:
        left,right=unpaired
    if stars: right=right[B['birth'][right]<=time]
    d={}
    for k in A:
        if k=='p':
            mid=once(A,B,ia,ib,f,dt,box,hermite)
            parts=[mid,A[k][left]+f*dt*A['v'][left],B[k][right]-(1-f)*dt*B['v'][right]]
        elif k in ('ids','id','birth'):
            parts=[A[k][ia],A[k][left],B[k][right]]
        else:
            a=A[k][ia]; b=B[k][ib]
            if k in ('h','rho','T','Td'):
                mid=np.exp(np.log(a)*(1-f)+np.log(b)*f)
            else: mid=a*(1-f)+b*f
            la=A[k][left];rb=B[k][right]
            if k=='m' and not stars: la=la*(1-f);rb=rb*f
            parts=[mid,la,rb]
        d[k]=np.concatenate(parts)
    d['p']-=box*np.floor(d['p']/box+.5)
    return d
def match(a,b):
    i,j,da,db=unique_pairs(a.pop('ids'),b.pop('ids'))
    if da or db: raise ValueError('Ambiguous gas identities')
    left=np.setdiff1d(np.arange(len(a['m'])),i)
    right=np.setdiff1d(np.arange(len(b['m'])),j)
    return i,j,(left,right)

def sink_pair(a,b):
    _,i,j=np.intersect1d(a['id'],b['id'],return_indices=True)
    left=np.setdiff1d(np.arange(len(a['id'])),i)
    right=np.setdiff1d(np.arange(len(b['id'])),j)
    b['v'][right]=0
    return i,j,(left,right)
