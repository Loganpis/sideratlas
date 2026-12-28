"""Small checks, external atomic data, optics, and refined frame replay."""
import argparse, csv, subprocess, ctypes
from film import (np,root,data,out,cache,read,digest,grids,physical,orbit,title,settings,
                  ensure,fetch,Fine,newframe,state)

def refs():
    with (root/'config/optical.csv').open() as f:
        return {int(r['year']):r for r in csv.DictReader(f)}

def check():
    a,b,w=grids()
    assert a.shape==(96,44,120) and b.shape==(96,44,158)
    assert np.allclose(w.sum(1),1) and np.allclose(b.dv@w,a.dv)
    assert settings()==read(root/'config/refined.json')
    t=physical(np.arange(960))
    assert abs(t[0])<1e-12 and t[480]==288 and abs(t[-1]-640)<1e-9 and np.min(np.diff(t))>0
    angles=np.array([orbit(i) for i in range(960)])
    assert np.min(np.diff(angles))>0 and abs(angles[-1]-1110)<1e-10
    assert title().getbbox()
    assert ctypes.CDLL(str(cache/'refine.so')).apply4
    assert ctypes.CDLL(str(cache/'physics.so')).ion
    reference=refs()
    assert list(reference)==list(range(0,641,4))
    assert max(float(r['closure']) for r in reference.values())<1e-5
    for stage in ('B0','B2'):
        if (cache/stage).exists():
            expected=read(root/'config/hydro.json')[stage]['solver']
            print(stage,'exact production executable',digest(cache/stage)==expected)
    print('Mesh, conservative overlap, 161 reference entries, optics, title and 960 camera states passed')

def atomic():
    from rates import generate
    info=read(root/'config/atomic.json')
    folder=data/'atomic'
    folder.mkdir(exist_ok=True,parents=True)
    for row in info['tables']:
        p=folder/row['file']
        if not p.exists():
            tmp=p.with_suffix('.part')
            subprocess.run(['curl','-fsSL',row['url'],'-o',tmp],check=True)
            assert digest(tmp)==row['sha256']
            tmp.replace(p)
        assert digest(p)==row['sha256']
    generate()
    meta=read(data/'coefficients.json')
    ref=info['coefficients']
    assert meta['pyneb']==ref['pyneb'] and meta['recombination']==ref['recombination']
    for ion in ('O3','N2'):
        for k in ('collisions','atom'):assert meta['lines'][ion][k]==ref['lines'][ion][k]
    np.testing.assert_allclose(meta['control_8000K_5000cm3'],ref['control_8000K_5000cm3'],rtol=1e-8,atol=0)

def optics(year):
    out.mkdir(exist_ok=True)
    for s,r in refs().items():
        if year is not None and s!=year:continue
        row=ensure(s)
        assert row['closure']<1e-5
        a=np.array([float(r[k+'_erg_s'])for k in ('Ha','O3','N2')])
        print(s,'yr, largest relative line-power difference',np.max(abs(row['lum']/a-1)),
              'exact cache',row['sha']==r['opt_sha256'],flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['check','atomic','optics','still'])
    p.add_argument('--year',type=int)
    p.add_argument('--frame',type=int,default=959)
    a=p.parse_args()
    if a.year is not None and a.year not in refs():p.error('Use a multiple of four from 0 through 640')
    if a.action=='check':check()
    if a.action=='atomic':atomic()
    if a.action=='optics':optics(a.year)
    if a.action=='still':
        i=a.frame
        if not 0<=i<=959:p.error('Expected 0 to 959')
        out.mkdir(exist_ok=True)
        layer=Fine().cast(fetch(640) if i==959 else state(i),orbit(i))
        newframe(layer,i).save(out/f'frame-{i:03d}.png')
