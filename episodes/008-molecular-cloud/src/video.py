"""Convert the accepted sRGB display codes to true BT.709 before limited-range encoding."""
import hashlib,json,subprocess
from fractions import Fraction
from pathlib import Path
import numpy as np
from PIL import Image

def srgb_to_709(code):
    x=np.asarray(code,dtype='d')/255
    light=np.where(x<=.04045,x/12.92,((x+.055)/1.055)**2.4)
    return np.where(light<.018,4.5*light,1.099*light**.45-.099)

def from709(code):
    x=np.asarray(code,dtype='d')/255
    light=np.where(x<.081,x/4.5,((x+.099)/1.099)**(1/.45))
    return np.rint(255*np.clip(np.where(light<=.0031308,12.92*light,1.055*light**(1/2.4)-.055),0,1)).astype('u1')

TO709=np.rint(65535*srgb_to_709(np.arange(256))).astype('<u2')
TOSRGB=from709(np.arange(256))

def encode_movie(files,out,fps=30):
    with Image.open(files[0]) as im:w,h=im.size
    tmp=out.with_suffix('.part.mp4')
    cmd=['ffmpeg','-v','error','-y','-f','rawvideo','-pixel_format','rgb48le','-video_size',f'{w}x{h}',
         '-framerate',str(fps),'-i','pipe:0','-an','-vf','format=gbrp16le,zscale=matrixin=gbr:rangein=full:matrix=709:range=limited:dither=ordered,format=yuv420p,setparams=range=limited:color_primaries=bt709:color_trc=bt709:colorspace=bt709',
         '-c:v','libx264','-crf','13','-preset','fast','-colorspace','bt709','-color_trc','bt709','-color_primaries','bt709','-color_range','tv',
         '-x264-params','colorprim=bt709:transfer=bt709:colormatrix=bt709','-movflags','+faststart',str(tmp)]
    proc=subprocess.Popen(cmd,stdin=subprocess.PIPE)
    try:
        for f in files:
            with Image.open(f) as im:
                assert im.size==(w,h)
                proc.stdin.write(TO709[np.asarray(im.convert('RGB'))].tobytes())
    finally:
        proc.stdin.close();code=proc.wait()
    if code:raise RuntimeError('Encoding failed')
    tmp.replace(out)

def check_stream(path,num,fps):
    probe=json.loads(subprocess.check_output(['ffprobe','-v','error','-select_streams','v:0','-show_entries',
        'stream=width,height,color_range,color_space,color_transfer,color_primaries,codec_name,pix_fmt,duration,duration_ts,avg_frame_rate,time_base:frame=best_effort_timestamp,width,height,pix_fmt,color_range,color_space,color_transfer,color_primaries',
        '-of','json',str(path)]))
    s=probe['streams'][0]
    assert [s[k] for k in ('codec_name','pix_fmt','color_range','color_space','color_transfer','color_primaries')]==['h264','yuv420p','tv','bt709','bt709','bt709']
    pts=[int(f['best_effort_timestamp'])*Fraction(s['time_base']) for f in probe['frames']]
    assert pts==[Fraction(i,fps) for i in range(num)] and int(s['duration_ts'])*Fraction(s['time_base'])==Fraction(num,fps)
    assert Fraction(s['avg_frame_rate'])==fps
    for frame in probe['frames']:
        assert all(frame[k]==s[k] for k in ('width','height','pix_fmt','color_range','color_space','color_transfer','color_primaries'))
    return s
