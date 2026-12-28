from fields import *
def ensure(s):
 p=cache/f'opt{s}.bin';q=p.with_suffix('.json')
 if p.is_file()and q.is_file()and digest(p)==read(q)['sha']:return read(q)
 a,d=snapshot(s)
 # lossless byte shuffle keeps the replay cache small
 raw=np.ascontiguousarray(a,dtype='<f4').view('u1').reshape(-1,4).T.copy()
 b=zlib.compress(raw.tobytes(),2)
 p.write_bytes(b);d['sha']=hashlib.sha256(b).hexdigest();dump(q,d)
 return d
@lru_cache(5)
def fetch(s):
 p=cache/f'opt{s}.bin';b=p.read_bytes()
 assert hashlib.sha256(b).hexdigest()==read(p.with_suffix('.json'))['sha']
 return np.frombuffer(zlib.decompress(b),'u1').reshape(4,-1).T.copy().view('<f4').reshape((4,*grids()[1].shape))
