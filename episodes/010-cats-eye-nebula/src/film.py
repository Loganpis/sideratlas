"""Reproject the accepted line and hot-column cache. No fluid or atomic data are changed."""
from transfer import *
from scipy.interpolate import CubicSpline
spin=CubicSpline([600,720,840,959],[900,1020,1080,1110],bc_type=((1,1.5),(1,.20)))
from PIL import ImageFont
import importlib.util
def orbit(i):
 # two standard revolutions followed by a continuous ease into a final oblique view
 if i<=600:return i*1.5
 return float(spin(i))

from concurrent.futures import ThreadPoolExecutor
from collections import deque
import subprocess as sp
import resource
def rss(who):
 return resource.getrusage(who).ru_maxrss/(1048576 if sys.platform=='darwin' else 1024)
import platform
name='SiderAtlas-No010-The-Cats-Eye-Nebula-Refined.mp4'
dst=mov/name;w_arc=16.65
parts=cache/'refined';parts.mkdir(exist_ok=True,parents=True)
opts='-vf scale=out_color_matrix=bt709:out_range=tv,format=yuv420p -an -c:v libx264 -threads 3 -preset fast -crf 12 -g 60 -keyint_min 60 -sc_threshold 0 -bf 0 -color_primaries bt709 -color_trc bt709 -colorspace bt709 -video_track_timescale 30000'.split()
def settings():
 return dict(width=1080,height=1920,fps=30,frames=960,knots_frame_year=story,clock='unchanged PCHIP',fixed_width_arcsec=w_arc,centre=[540,1092],position_angle_deg=22,axis_from_sky_deg=35,distance_pc=1310,azimuth='1.5 deg/frame until frame 600, then clamped cubic spline',spline_knots=[[600,900],[720,1020],[840,1080],[959,1110]],slopes=[1.5,.20],grid=NP,pixel_arcsec=dp,step_px=stride,radial_samples=4,psf_fwhm=FWHM,tone='src/transfer.py',channels=['Ha','O3','N2','hot_pressure_column'],opts=opts,segment_frames=60)
def single(i,P):
 yr=float(physical(i));lo=min(636,4*int(yr//4));w=(yr-lo)/4
 A=state(i);angle=orbit(i);L=P.cast(A,angle)
 total=L.sum((1,2),dtype=float)*dp**2;input0=A.sum((1,2,3),dtype=float)*pix**2
 err=max(abs(total-input0)/np.maximum(input0,1e-28))
 assert err<2.e-5 and (L>=0).all() and (L[3].max()==0)==(A[3].max()==0)
 loss=L[:,:,abs(np.arange(NP)-NP//2)*dp>w_arc/2].sum((1,2),dtype=float)*dp**2/np.maximum(total,1.e-28)
 im=newframe(L,i,w_arc)
 a=np.asarray(im)[440:1770:4,::4];f=a.astype('f')
 y=f@np.array([.2126,.7152,.0722],dtype='f')
 (parts/f'q{i:03d}.z').write_bytes(zlib.compress(a.tobytes(),1))
 report=dict(i=i,yr=yr,lo=lo,u=w,azimuth=angle,projected_max_rel_err=err,max_loss=max(loss),source_Y=y.mean(),sky_peak=int(a.max()),pre_white=(a.min(-1)>=252).mean(),**dict(zip(labs+['P'],total)))
 return im.tobytes(),report
def path(i):return parts/f'piece-{i:03d}.mp4'
def make(i,P,sig,pool):
 f=path(i);log=f.with_suffix('.json')
 if log.is_file() and f.is_file() and all((parts/f'q{j:03d}.z').exists()for j in range(i,i+60)):
  a=read(log)
  if a['input']==sig and a['hash']==digest(f):return a
 t0=time.monotonic();tmp=f.with_suffix('.partial.mp4')
 proc=sp.Popen(['ffmpeg','-hide_banner','-v','error','-y','-f','rawvideo','-pix_fmt','rgb24','-s','1080x1920','-r','30','-i','-']+opts+[tmp],stdin=sp.PIPE)
 data=[];q=deque()
 try:
  for j in range(i,i+62):
   if j<i+60:q.append(pool.submit(single,j,P))
   if j>=i+2:
    raw,row=q.popleft().result()
    proc.stdin.write(raw);data.append(row)
 finally:
  proc.stdin.close();ret=proc.wait()
 assert ret==0;tmp.replace(f)
 a=dict(start=i,input=sig,hash=digest(f),seconds=time.monotonic()-t0,records=data)
 dump(log,a)
 print('completed',i+60,'time',round(a['seconds'],2),'max brightness step',round(float(np.max(abs(np.diff([r['source_Y'] for r in data])))),3),'MiB',rss(0),flush=True)
 return a
def production():
 begin=time.monotonic()
 from pathlib import Path
 for folder in (out,mov):folder.mkdir(exist_ok=True)
 cfg=settings()
 expected=read(root/'config/refined.json')
 expected['tone']='src/transfer.py'
 assert cfg==expected
 with (root/'config/optical.csv').open() as stream:reference=list(csv.DictReader(stream))
 assert [int(r['year'])for r in reference]==list(range(0,641,4))
 hashes=[]
 for row in reference:
  p=cache/('opt'+row['year']+'.bin')
  value=digest(p)
  assert value==read(p.with_suffix('.json'))['sha']
  if value!=row['opt_sha256'] and os.environ.get('LOCAL_REPLAY')!='1':
   raise ValueError(f'Non-reference field {p}')
  hashes.append(value)
 sig=hashlib.sha256((json.dumps(cfg)+''.join(hashes)+''.join(digest(p)for p in sorted((root/'src').glob('*.*')))).encode()).hexdigest()
 P=Fine();title()
 with ThreadPoolExecutor(max_workers=2)as pool:logs=[make(i,P,sig,pool)for i in range(0,960,60)]
 listing=parts/'parts.txt';listing.write_text(''.join(f"file '{path(a['start']).name}'\n"for a in logs))
 sp.run(['ffmpeg','-v','error','-y','-f','concat','-safe','0','-i',listing,'-c','copy','-video_track_timescale','30000','-movflags','+faststart',dst],check=True)
 log=[r for a in logs for r in a['records']];rows('refined-frames',log)
 assert len(log)==960 and all(r['i']==i for i,r in enumerate(log))and np.min(np.diff([r['yr']for r in log]))>0
 report=dict(sig=sig,output_hash=digest(dst),elapsed=time.monotonic()-begin,render_s=sum(r['seconds']for r in logs),python_peak_MiB=rss(0),subprocess_peak_MiB=rss(-1),max_loss=max(r['max_loss']for r in log),flux_error=max(r['projected_max_rel_err']for r in log),ffmpeg=sp.check_output(['ffmpeg','-version']).decode().splitlines()[0],platform=platform.platform(),version=sys.version,chunks=[{k:v for k,v in a.items()if k!='records'} for a in logs])
 dump(out/'refined-run.json',report);print(str(report)[:440])
if __name__=='__main__':production()
