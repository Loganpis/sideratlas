"""Fixed stretches applied to physical images. These gains are display parameters."""
from model import *
from PIL import Image, ImageDraw, ImageFont
FONTS=ROOT.parents[1]/'shared/fonts'
def encode(im):
    return Image.fromarray(np.rint(255*np.clip(im,0,1)).astype('uint8'))

def stretch(x):
    y=np.arcsinh(np.maximum(x,0))/np.arcsinh(32.)
    return np.where(y<.65,y,.65+.35*(-np.expm1(-np.maximum(y-.65,0)/.35)))

def stamp(img):
    im=img.copy();w,h=im.size; dr=ImageDraw.Draw(im)
    def font(size,bold=False):
        return ImageFont.truetype(str(FONTS/('lmroman12-bold.otf' if bold else 'lmroman10-regular.otf')),size)
    col=(250,248,241); f=font(round(.033*w))
    dr.text((.076*w,.133*h),'@sideratlas',font=f,fill=col,stroke_width=1,stroke_fill=(18,24,26))
    dr.text((.924*w,.133*h),'NO.008',font=f,fill=col,anchor='ra',stroke_width=1,stroke_fill=(18,24,26))
    size=round(.068*w)
    tf=font(size,True)
    while dr.textlength('THE MOLECULAR CLOUD',font=tf)>.85*w:
        size-=1
        tf=font(size,True)
    dr.text((w/2,.164*h),'THE MOLECULAR CLOUD',font=tf,fill=col,anchor='ma',stroke_width=1,stroke_fill=(18,24,26))
    return im
def composite(q,gain):
    linear=np.stack([gain*q['ha']/2.4e-6,q['f160']/150,q['f250']/67],axis=-1)+q['star']/3.e-6
    return stretch(linear)
