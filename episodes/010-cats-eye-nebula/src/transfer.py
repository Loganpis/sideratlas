from sample import *
def grade(layer):
 h,o,n,p=layer
 h=h*1.e12;o=o*1.e12;n=n*68e12
 # Absolute, monotone light scale. Two smooth shoulders allow faint structure and bright headroom.
 v=.60*o+.55*h+.30*n
 u=np.arcsinh(v/.46)
 val=.48*(1-np.exp(-(u/1.35)**2.1))+.45*(1-np.exp(-(u/4.7)**3))+.045*(1-np.exp(-u/2.5))
 # Excitation colors from global, regularized line ratios. No pixel position or time in the transfer.
 red=(n/(.40*h+.00015))**4.75
 red=red/(1+red)
 ion=(o/(2.29*h+.0008))**7.5
 ion=ion/(1+ion)
 c=np.stack([.085+1.18*red,.26+.36*(1-red)+.56*ion*(1-red**2),.26+.60*(1-red)+.57*(1-ion)],-1)
 c=c/(np.sum(c**9,axis=-1,keepdims=True)**(1/9))
 white=.105+.235*(1-np.exp(-(u/2.32)**3))+.205*(1-np.exp(-np.maximum(u-3.1,0)**2/10))
 c+=white[...,None]*(1-c)
 rgb=c*val[...,None]
 # Pressure has a separate, fixed violet transfer, preserving the rim seen through the column.
 k=.77*(1-np.exp(-(np.arcsinh(p/10)/1.72)**1.62))
 rgb=rgb*(1-k[...,None])+np.array([.91,.16,.94],dtype='f')*k[...,None]
 return np.clip(rgb,0,1)
def newframe(l,i,width=16.65):
 rgb=grade(l)
 im=Image.new('RGB',(1080,1920))
 pixel=dp if len(l[0])==NP else pix
 scale=width/1080/pixel
 y0=445;y1=1740
 pic=Image.fromarray(np.uint8(np.rint(rgb*255))[::-1,::-1]).transform((1080,y1-y0),Image.Transform.AFFINE,(scale,0,len(l[0])/2-540*scale,0,scale,len(l[0])/2+(y0-1092)*scale),resample=Image.Resampling.BICUBIC)
 im.paste(pic,(0,y0))
 im.paste(title(),mask=title())
 return im
