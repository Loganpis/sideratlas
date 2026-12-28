"""Portable replay of the held-Hα master. No network activity."""
import argparse, csv, hashlib, json
from model import ROOT, WORK, DATA, ATOMIC, CFG, np
from schedule import TIMES, EPOCH, segments, required, line_pair
from render import draw, done, framepath, metadata
from images import stamp, Image
from project import camera
from transfer import transfer
from video import encode_movie, check_stream
from snapshots import STARS, ROLES
from motion import predict
from pathlib import Path

def sources(first,last):
    roles={}
    for lo,hi,frames in segments(first,last):
        for i,k in required(lo,hi,frames,False).items():
            if i not in roles or len(ROLES[k])>len(ROLES[roles[i]]):roles[i]=k
    return dict(sorted(roles.items()))

def reference():
    with (ROOT/'config/reference.csv').open() as f:return list(csv.DictReader(f))

def check():
    assert np.array_equal(camera('A'),CFG['camera']['rotation'])
    assert hashlib.sha256(ATOMIC.read_bytes()).hexdigest()=='1e7a00ca011c44d97e236358b00b5c718236d3ba7eb09696a78eb1fb26b43965'
    ref=reference()
    assert len(ref)==960 and np.all(np.diff(TIMES)>0)
    visited=[]
    for lo,hi,frames in segments(0,959):
        for j in frames:
            row=ref[j]
            assert (lo,hi,line_pair(EPOCH[j])[0])==tuple(int(row[k]) for k in ('gas_left','gas_right','Halpha_left'))
            assert int(row['frame'])==j and abs(TIMES[j]-float(row['age_Myr']))<1e-10
            visited.append(j)
    assert visited==list(range(960))
    assert stamp(Image.new('RGB',(1080,1920))).getbbox()
    # Synthetic unit fixture only. One fully ionized element and one attenuated source.
    v=np.ones(1,'f')
    d=dict(p=np.zeros((1,3),'f'),h=v*.6,m=v,rho=12*v,dust=v*.01,T=1e4*v,Td=22*v,
           X=v*.7155,xp=v,xe=v,uv=v*0)
    star=dict(p=d['p'],R=v,L=v)
    raw,ha=transfer(d,star,90,True)
    ir=transfer(d,star,90)
    assert 0<ha.sum()<=raw.sum() and ir['star'].sum()>0 and ir['f160'].sum()>0
    d['v']=np.zeros_like(d['p'])
    one=np.array([0])
    assert np.allclose(predict(d,d,one,one,.5,.1,10,True)['m'],v)
    print('960 timestamps, gas brackets, held Hα, shared assets and small transfer test passed')
    print('Snapshots by highest required field set', {k:list(sources(0,959).values()).count(k) for k in ('tracked','line','inventory')})

def verify(first,last):
    ref=reference()
    exact=0
    for j in range(first,last+1):
        assert done(j,False),j
        record=json.loads(metadata(j).read_text())
        assert len(record['star_ids'])==int(ref[j]['sinks']) and abs(record['gas_mass_error'])<1e-6
        with Image.open(framepath(j)) as img:
            assert img.size==(1080,1920) and img.mode=='RGB'
            sha=hashlib.sha256(img.tobytes()).hexdigest()
        assert sha==record['pixel_sha256']
        exact+=int(sha==ref[j]['RGB_sha256'])
    print('Pixel-exact frames compared with original production',exact,'of',last-first+1)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['check','inputs','render','verify','encode'])
    p.add_argument('--first',type=int,default=0)
    p.add_argument('--last',type=int,default=959)
    a=p.parse_args()
    if not 0<=a.first<=a.last<=959:p.error('Expected 0 <= first <= last <= 959')
    if a.action=='check':check()
    if a.action=='inputs':
        for i,k in sources(a.first,a.last).items():
            print(k,CFG['archive_base']+CFG['run']+f'snapshot_{i:03d}.hdf5')
    if a.action=='render':
        for folder in ('frames','metadata','lines'):(WORK/folder).mkdir(parents=True,exist_ok=True)
        for lo,hi,frames in segments(a.first,a.last):
            draw(lo,hi,frames)
            print('Gas interval',lo,hi,flush=True)
    if a.action in ('render','verify'):verify(a.first,a.last)
    if a.action=='encode':
        verify(0,959)
        target=WORK/'SiderAtlas-No008-The-Molecular-Cloud.mp4'
        encode_movie([framepath(i) for i in range(960)],target)
        print(check_stream(target,960,30))
