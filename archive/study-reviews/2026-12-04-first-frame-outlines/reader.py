"""Anatomical reading views without detector masks or seed proposals, coordinates in the 2x grid."""
from frames import *
from scipy.ndimage import gaussian_filter
def show(c,orient,inds,ncol=4,crop=None,scale=1):
 a=np.load(S/(c+'.npy'));sm=gaussian_filter(a,(0,1.2,1.2));rg=max(4,np.percentile(sm,99.85))
 # Linear intensity and independent high-pass display of fine cortical detail.
 lo=gaussian_filter(sm,(0,9,9));hp=sm-lo
 L=np.uint8(np.clip((sm+.5)/rg,0,1)*255)
 F=np.uint8(np.clip(.50+hp/(.55*rg),0,1)*255)
 Q=np.stack([L,L,L],axis=3)
 def plane(vol,i):
  if orient=='xy':return vol[i]
  if orient=='xz':return np.repeat(vol[:,i],6,axis=0)
  return np.repeat(vol[:,:,i],6,axis=0)
 x0,y0,x1,y1=crop or (0,0,256,256 if orient=='xy' else 246)
 w=(x1-x0)*scale;h=(y1-y0)*scale
 img=Image.new("RGB", ((w+1)*ncol,(h+18)*((len(inds)+ncol-1)//ncol)))
 for j,i in enumerate(inds):
  p=plane(F,i)[y0:y1,x0:x1];im=Image.fromarray(p).resize((w,h)).convert('RGB');dd=ImageDraw.Draw(im)
  for x in range(((x0+19)//20)*20,x1,20):
   dd.text(((x-x0)*scale,0),str(x),fill='cyan')
  for y in range(((y0+19)//20)*20,y1,20):
   dd.text((0,(y-y0)*scale),str(y),fill='cyan')
  xx=(j%ncol)*(w+1);yy=(j//ncol)*(h+18);img.paste(im,(xx,yy));ImageDraw.Draw(img).text((xx,yy+h+2),f'{c} {orient} {i}',fill='white')
 img.save(S/(c+'_'+orient+'_detail.jpg'),quality=93)
if __name__=='__main__':
 for c in 'JKLM':
  for ori,inds,nc in [('xy',range(3,38,2),6),('xz',range(16,242,12),7),('yz',range(16,242,12),7)]:show(c,ori,inds,nc)
