from frames import *
def detail(c,box,zs,tag):
 x0,y0,x1,y1=box;zs=list(zs);a=gaussian_filter(np.load(S/(c+'.npy')),(0,1,1));crop=a[zs,y0:y1,x0:x1]
 high=np.percentile(crop,99.6);low=np.percentile(crop,1);h=(y1-y0)*4;w=(x1-x0)*4;cols=5;out=Image.new('RGB',((w+2)*cols,(h+22)*((len(zs)+cols-1)//cols)))
 for i,(z,r) in enumerate(zip(zs,crop)):
  # Linear gray scale throughout a local sequence, avoiding bright junction clipping.
  im=Image.fromarray(np.uint8(255*np.clip((r-low)/(high-low),0,1))).resize((w,h)).convert('RGB');d=ImageDraw.Draw(im)
  for x in range((x0+4)//5*5,x1,5):
   d.line(((x-x0)*4,0,(x-x0)*4,4),fill='cyan')
   if x%10==0:d.text(((x-x0)*4,3),str(x),fill='cyan')
  for y in range((y0+4)//5*5,y1,5):
   d.line((0,(y-y0)*4,4,(y-y0)*4),fill='cyan')
   if y%10==0:d.text((1,(y-y0)*4),str(y),fill='cyan')
  xx=(i%cols)*(w+2);yy=(i//cols)*(h+22);out.paste(im,(xx,yy));ImageDraw.Draw(out).text((xx+3,yy+h+2),f'{c}  z={z}',fill='white')
 out.save(S/(c+'_'+tag+'.png'))
if __name__=='__main__':
 detail('K',(120,90,176,137),range(10,20),'small')
 detail('K',(94,149,137,207),range(11,21),'cleft')
 detail('L',(62,117,103,174),range(9,17),'cleft')
 detail('J',(56,89,99,137),range(12,21),'seam')
 detail('M',(114,84,169,137),range(13,21),'seam')
