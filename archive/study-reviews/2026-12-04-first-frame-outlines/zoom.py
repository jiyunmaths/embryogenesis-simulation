from frames import *
from PIL import ImageOps
def make(code,box,zs,tag,extent=2):
 a=gaussian_filter(np.load(S/(code+'.npy')),(0,1.0,1.0));lo=gaussian_filter(a,(0,8,8));x0,y0,x1,y1=box
 # Fixed mapping within a stack, including orthogonal sections.
 rg=max(3,np.percentile(a,99));q=np.uint8(np.clip((a+0.5)/(rg*0.95),0,1)*255);f=np.uint8(255*np.clip(.5+(a-lo)/(.7*rg),0,1))
 w=(x1-x0)*extent;h=(y1-y0)*extent;ncol=6
 dis=Image.new("RGB", ((w+1)*ncol,(2*h+23)*((len(zs)+ncol-1)//ncol)))
 for j,z in enumerate(zs):
  xx=j%ncol*(w+1);yy=j//ncol*(2*h+23)
  for n,a2 in enumerate((q,f)):
   u=Image.fromarray(a2[z,y0:y1,x0:x1]).resize((w,h)).convert('RGB');d=ImageDraw.Draw(u)
   for x in range(((x0+9)//10)*10,x1,10):
    d.line(((x-x0)*extent,0,(x-x0)*extent,3),fill='cyan')
    if x%20==0:d.text(((x-x0)*extent+1,0),str(x),fill='cyan')
   for y in range(((y0+9)//10)*10,y1,10):
    d.line((0,(y-y0)*extent,3,(y-y0)*extent),fill='cyan')
    if y%20==0:d.text((1,(y-y0)*extent),str(y),fill='cyan')
   dis.paste(u,(xx,yy+n*h))
  ImageDraw.Draw(dis).text((xx+3,yy+h*2+2),f'{code}  z={z}',fill='white')
 dis.save(S/(code+'_'+tag+'.jpg'),quality=95)
if __name__=='__main__':
 make('K',(86,90,180,204),list(range(9,22)),'detail',2)
 make('L',(55,89,128,185),list(range(8,19)),'detail',2)
 make('J',(55,155,125,228),list(range(11,22)),'detail',2)
 make('M',(105,58,188,159),list(range(6,18)),'detail',2)
