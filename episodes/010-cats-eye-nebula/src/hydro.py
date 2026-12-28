"""Portable driver for the production B0 parent and its B2 continuation only."""
import argparse, shutil, struct, subprocess
from graph import Grid, weights, pressure, cache
from base import root, read, dump, digest, hyd, np, zlib, os, hashlib
yr=.00315576
Tu=1.67262192369e-24*1.4/2.2*1e14/1.380649e-16
M=1.98847e33/31557600./1.e21
record=read(root/'config/hydro.json')

def initial():
    # Preserve the parent arithmetic, including its uniform outer-grid width.
    outer=np.linspace(.36,1.60,101)
    full=np.r_[.36-.0124*np.arange(20,0,-1),outer]
    g=Grid('B0')
    assert np.allclose(g.R,full,rtol=0,atol=5e-16)
    c=np.cos(g.T)
    f=lambda x:x*(1-2*x*x/3+x**4/5)
    b=(1+4*np.diff(f(c))/np.diff(c))/(1+32/15)
    def slow(R,dr):
        x=.5*(R[1:]+R[:-1])
        a=np.sqrt(1/12)*dr
        def w(t):
            t=np.clip(t,0.,1.)
            return t*t*(3-2*t)
        y=.5*(w((x+a-.36)/.34)+w((x-a-.36)/.34))
        rho=1e-5*M/(4*np.pi*.15)*(.06*(1-y)+b[:,None]*y)*dr/(np.diff(R**3)/3)
        z=np.zeros((*rho.shape,9),'<f8')
        z[...,0]=rho
        z[...,1]=.15*rho
        z[...,4]=rho*(1.5*8150/Tu+.5*.15**2)
        z[...,5]=rho*np.clip((.84-R[:-1])/dr,0,1)
        return z
    z=slow(full,np.diff(full))
    z[:,:20,5]=0
    z[:,20:]=slow(outer,np.diff(outer)[0])
    return np.broadcast_to(z,(*g.shape,9)).copy()

def restart(file,g,year):
    shape=np.add(g.shape,4)
    with file.open('rb') as f:h=f.read(8192)
    t,dt,n,size=struct.unpack_from('<ddiq',h,h.index(b'<par_end>\n')+106)
    assert abs(t/yr-year)<1e-8 and dt>0 and n>0 and size==72*np.prod(shape)
    raw=np.fromfile(file,'<f8',offset=file.stat().st_size-size)
    u=raw.reshape(9,*shape)[:,2:-2,2:-2,2:-2].copy()
    assert np.isfinite(u).all() and min(pressure(u).min(),u[0].min())>0
    return u

def remap(file):
    a,b=Grid('B0'),Grid('B2')
    u=restart(file,a,288)
    v=u@weights(b,a).T
    err=abs((v*b.dv).sum(-1)-(u*a.dv).sum(-1))
    scale=np.maximum((abs(u)*a.dv).sum(-1),1e-22)
    assert (err/scale).max()<2e-12 and min(pressure(v).min(),v[0].min())>0
    return v.transpose(1,2,3,0).copy()

def compare(key,label,actual,expected):
    if actual!=expected:
        print(key,label,'differs from archived reference',actual)
        if os.getenv('LOCAL_REPLAY')!='1':raise ValueError('Check build, inputs and numerical environment')

def write_initial(key):
    cache.mkdir(exist_ok=True)
    z=initial() if key=='B0' else remap(hyd/'runs/B0-288/sphere.final.rst')
    h=hashlib.sha256(z).hexdigest()
    compare(key,'initial',h,record[key]['initial'])
    f=cache/(key+'.bin')
    if f.exists():assert digest(f)==h
    else:z.tofile(f)
    print(key,'initial state',h)
    return f

def pack(key,wd,g,t):
    f=wd/f's{t//4:03d}.bin'
    a=np.fromfile(f,'<f4').reshape(*g.shape,9)
    assert np.isfinite(a).all() and min(a[...,0].min(),a[...,4].min())>0
    raw=a.view('u1').reshape(*g.shape,9,4).transpose(3,4,0,1,2)
    buf=zlib.compress(raw.tobytes(),2)
    h=hashlib.sha256(buf).hexdigest()
    compare(key,t,h,record[key]['snapshots'][str(t)])
    path=hyd/key/f.with_suffix('.z').name
    if path.exists():assert digest(path)==h
    else:path.write_bytes(buf)
    assert np.array_equal(g.load(t).transpose(1,2,3,0),a)

def advance(key):
    g=Grid(key)
    exe=cache/key
    compare(key,'solver',digest(exe),record[key]['solver'])
    start=write_initial(key)
    (hyd/key).mkdir(parents=True,exist_ok=True)
    previous=None
    first=0 if key=='B0' else 288
    for end in record[key]['stops']:
        wd=hyd/'runs'/f'{key}-{end}'
        # Never reuse a partially completed segment.
        wd.mkdir(parents=True,exist_ok=False)
        shutil.copyfile(root/'solver'/('B.in' if key=='B0' else 'E.in'),wd/'input')
        cmd=[str(exe),'-i','input',f'time/tlim={end*yr:.16g}']
        if previous is None:shutil.copyfile(start,wd/'start.bin')
        else:cmd+=['-r',str(previous)]
        with (wd/'run.log').open('w')as f:
            subprocess.run(cmd,cwd=wd,stdout=f,stderr=subprocess.STDOUT,check=True)
        for t in range(first,end+1,4):pack(key,wd,g,t)
        previous=wd/'sphere.final.rst'
        u=restart(previous,g,end)
        u[4]=pressure(u)
        assert np.allclose(u,g.load(end),rtol=1.5e-7,atol=1e-14)
        compare(key,'restart',digest(previous),record[key]['restart'][str(end)])
        print(key,end,'yr',flush=True)
        first=end+4

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',choices=['init','B0','B2'])
    action=p.parse_args().stage
    if action=='init':write_initial('B0')
    else:advance(action)
