from schedule import *
from snapshots import state,catalog
from motion import match,sink_pair,predict
from transfer import transfer,actual_line
from project import stellar_image
from images import stamp,encode,composite
from model import dump
import hashlib

def framepath(j,ab=False):
    return STAGE/('ab' if ab else 'frames')/f'{j:03}.png'

def metadata(j,ab=False):
    return (STAGE/('ab' if ab else 'metadata'))/f'{j:03}.json'

def done(j,ab):
    return metadata(j,ab).is_file() and framepath(j,ab).is_file()

def save_record(p,record):
    tmp=p.with_suffix('.tmp');dump(tmp,record);tmp.replace(p)

def native(j,q,s,rec):
    a,b,w=line_pair(EPOCH[j])
    w=0.
    h=actual_line(a,1080)
    q['ha']=h
    rgb=composite(q,.5)
    img=stamp(encode(rgb));p=framepath(j);img.save(p,compress_level=2)
    rec.update(frame=j,pts_s=j/30,actual_left=a,actual_right=b,ha_source_Myr=a*DT,ha_right_Myr=b*DT,weight=w,
        pixel_sha256=hashlib.sha256(img.tobytes()).hexdigest(),ceiling_fraction=np.mean(rgb>=254.5/255,axis=(0,1)),
        integrals={k:q[k].sum(dtype='d')*(15/1080)**2 for k in ('f160','f250','star','ha')})
    save_record(metadata(j),rec)

def draw(lo,hi,frames):
    direct=POLICY.get(lo,[])
    epochs,ages,width=EPOCH,TIMES,1080
    def finished(j):return done(j,False)
    def projector(d,s):return transfer(d,s,width)
    consumer=native
    if frames is None:
        frames=np.flatnonzero((epochs>=lo-1e-8)&((epochs<hi-1e-8)|((hi==4050)&(epochs<=4050+1e-8))))
    if all(finished(j) for j in frames):return
    project_material=projector
    a,sa,t0,box=state(lo,True);b,sb,t1,_=state(hi,True)
    i,k,u=match(a,b)
    m0,m1=[d['m'].sum(dtype='d') for d in (a,b)]
    # Actual component holds apply only within specifically failed, then subdivided intervals.
    hold160=any(v.startswith('f160') for v in direct)
    hold250=any(v.startswith('f250') for v in direct)
    holdstar=any(v.startswith('star_') for v in direct)
    obs=None
    if hold160 or hold250 or holdstar:
        obs=project_material(a,sa)
    measured={}
    for j in frames:
        if finished(int(j)):continue
        age=float(ages[j]);x=float(epochs[j]);f=float(np.clip((age-t0)/(t1-t0),0,1))
        nl=min(4040,max(200,int(np.floor((x+1e-8)/10))*10));nr=nl+10
        if not len(sb['id']) and not len(sa['id']):
            sl,sr=sa,sb;sl0,sr0=lo,hi
        else:
            if nl not in measured:measured[nl]=catalog(nl)
            if nr not in measured:measured[nr]=catalog(nr)
            sl,sr=measured[nl],measured[nr];sl0,sr0=nl,nr
        si,sj,us=sink_pair(sl,sr)
        fstar=np.clip((x-sl0)/(sr0-sl0),0,1)
        if (1-fstar)<1e-8:s=sr
        elif fstar<1e-8:s=sl
        else:s=predict(sl,sr,si,sj,fstar,(sr0-sl0)*DT,box,False,True,age,unpaired=us)
        physical_star_hold='native_stellar_photometry' in direct and 1-fstar>1e-8
        if physical_star_hold:
            # Use the latest actual intrinsic luminosity/radius for persistent stars.
            # Foreground attenuation still uses the evolving 3D gas and the moving source.
            _,old,new=np.intersect1d(sl['id'],s['id'],return_indices=True)
            s=dict(s)
            for key in ('L','R'):
                s[key]=s[key].copy()
                s[key][new]=sl[key][old]
        assert not np.any(s['birth']>age+1e-7)
        if f<1e-9:d=a
        elif 1-f<1e-9:d=b
        else:d=predict(a,b,i,k,f,t1-t0,box,True,unpaired=u)
        mass=d['m'].sum(dtype='d');q=project_material(d,s);del d
        held=['native_stellar_photometry'] if physical_star_hold else []
        received=q['attenuated'].copy()
        if obs is not None and f<1-1e-8:
            for use,key in [(hold160,'f160'),(hold250,'f250')]:
                if use:q[key]=obs[key];held.append(key)
            if holdstar:
                # Preserve source motion and birth times. Hold measured transmitted flux for
                # continuing, previously in-frame sinks. Newly observed sinks use the normal transfer.
                _,old,new=np.intersect1d(sa['id'],s['id'],return_indices=True)
                valid=obs['visible'][old]
                received[new[valid]]=obs['attenuated'][old[valid]]
                q['star']=stellar_image(*q['stxy'].T,q['visible'],received,width,width*16//9,q['pixel'])
                held.append('persistent_star_flux')
        if consumer is not None:
            consumer(int(j),q,s,dict(gas=[lo,hi],fraction=f,age_Myr=age,star_epochs=[sl0,sr0],held=held,
                gas_mass_error=mass/((1-f)*m0+f*m1)-1,star_ids=s['id'],star_births_Myr=s['birth'],
                bolometric_Lsun=float(s['L'].sum(dtype='d')),received_stellar=received.sum(dtype='d',where=q['visible'][:,None])))
            continue
