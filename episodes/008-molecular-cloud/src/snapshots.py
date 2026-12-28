"""Read the native public HDF5 outputs in simulation units."""
from model import *
STARS={'Coordinates','Velocities','BH_Mass','ProtoStellarAge','ProtoStellarRadius_inSolar','StarLuminosity_Solar','ParticleIDs'}
GAS={'Coordinates','Masses','Density','SmoothingLength','DustToGasRatio_Local','Dust_Temperature','Temperature','HII','ElectronAbundance'}
TRACK={'Velocities','ParticleIDs','ParticleIDGenerationNumber','ParticleChildIDsNumber'}
LINE=GAS-{'Dust_Temperature'}
ROLES={'tracked':GAS|TRACK,'map':GAS,'tracks':TRACK,'line':LINE,'inventory':set()}
DT=.002467488021902806
def inputs(i):
    p=DATA/f'snapshot_{i:03d}.hdf5'
    if not p.is_file():raise FileNotFoundError(p)
    return [p]

def inventory(i):
    fields={}
    for p in inputs(i):
        with h5py.File(p) as f:
            for group in ('PartType0','PartType5'):
                if group in f:
                    for k in f[group]:fields.setdefault((group,k),p)
    return fields
def load_sinks(f):
    h=f['Header'].attrs;l=h['UnitLength_In_CGS'];m=h['UnitMass_In_CGS'];v=h['UnitVelocity_In_CGS']
    s={}
    if 'PartType5' in f:
        g=f['PartType5']
        for name,k,scale in [('Coordinates','p',l/PC),('Velocities','v',v*MYR/PC),('BH_Mass','m',m/MS),('ProtoStellarAge','birth',l/v/MYR),
                          ('ProtoStellarRadius_inSolar','R',1),('StarLuminosity_Solar','L',1)]:
            s[k]=g[name][:].astype('f')*np.float32(scale)
        s['p']-=np.float32(h['BoxSize']*l/(2*PC));s['id']=g['ParticleIDs'][:]
    else:
        s={k:np.zeros((0,3) if k in ('p','v') else 0,'f') for k in ('p','v','m','birth','R','L','id')}
    return s
def catalog(i):
    available=inputs(i)
    for p in available:
        with h5py.File(p) as f:
            if f['Header'].attrs['NumPart_Total'][5]==0 or ('PartType5' in f and STARS.issubset(f['PartType5'])):return load_sinks(f)
    raise FileNotFoundError(f'Stellar catalogue missing at {i}')
def state(i,tracking=False,for_line=False):
    files=inventory(i)
    src=files['PartType0','Coordinates']
    # Resolve mixed field packages without creating a third copy of a full native dataset.
    with h5py.File(src) as f:
        hdr=dict(f['Header'].attrs);n=hdr['NumPart_Total'][0]
    l,m,v=[hdr[f'Unit{k}_In_CGS'] for k in ('Length','Mass','Velocity')]
    spec=[('Coordinates','p',l/PC),('Masses','m',m/MS),('Density','rho',m/l**3*1e24),
          ('SmoothingLength','h',l/PC),('Temperature','T',1),('Dust_Temperature','Td',1),('DustToGasRatio_Local','dust',1),
          ('HII','xp',1),('ElectronAbundance','xe',1)]
    if tracking:spec.append(('Velocities','v',v*MYR/PC))
    d={}
    for name,key,scale in spec:
        if for_line and key=='Td':continue
        with h5py.File(files['PartType0',name]) as f:d[key]=f['PartType0'][name][:].astype('f')*np.float32(scale)
    d['p']-=np.float32(hdr['BoxSize']*l/(2*PC))
    d['X']=np.full(n,.7155,'f');d['uv']=np.zeros(n,'f')
    if tracking:
        ids=[]
        for name in ('ParticleIDs','ParticleIDGenerationNumber','ParticleChildIDsNumber'):
            with h5py.File(files['PartType0',name]) as f:ids.append(f['PartType0'][name][:])
        d['ids']=np.column_stack(ids).astype('uint64',copy=False)
    return d,catalog(i),hdr['Time']*l/v/MYR,hdr['BoxSize']*l/PC
