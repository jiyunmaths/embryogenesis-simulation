from frames import *
from PIL import ImageDraw
def lock(files,output):
 from datetime import datetime,timezone
 q={str(i.relative_to(P)):sha(i) for i in files};dest=P/output
 if dest.exists():assert json.loads(dest.read_text())['files']==q
 else:dump(dest,dict(time=datetime.now(timezone.utc).isoformat(),files=q))
def generate():
 sys.path.insert(0,str(OLD));from phantoms import lens,positions,amplitudes
 from scipy.ndimage import gaussian_filter
 k=json.loads((S/'key.json').read_text());rng=np.random.default_rng(602147);cs=rng.permutation(list('ABCDEFGH')).tolist()
 meta={}
 for e in IDS:
  background=np.load(S/(k[e]+'_det.npy'));sites=rng.choice(6,2,replace=False).tolist()
  for added,site in zip((True,False),sites):
   code=cs.pop();centers=positions(site,4,8,2,'lateral',0);mid=np.rint(centers.mean(axis=0)/SP).astype(int);sgn=int(rng.choice([-1,1]));fy,fx=map(bool,rng.integers(0,2,2))
   start=mid-[4,16,20]+[0,int(rng.integers(-2,3)),int(rng.integers(-2,3))];w=tuple(slice(j,j+n) for j,n in zip(start,(9,33,41)))
   arr=background[w].copy();ab=np.zeros_like(arr)
   for i,c in enumerate(centers):
    scale=(1+sgn*(1-2*i)*.35)**(1/3);bb,prop,_=lens(arr.shape,c-start*SP,4*scale,8*scale);ab[bb]+=prop
   if added:arr-=.75*np.maximum(0,arr)*np.minimum(1,ab)
   if fy:arr=arr[:,::-1,:]
   if fx:arr=arr[:,:,::-1]
   np.save(S/(code+'_blind.npy'),arr)
   meta[code]=dict(embryo=e,added=added,site=site,sign=sgn,fy=fy,fx=fx,start=start.tolist());render(code,arr)
 dump(S/'panel_key.json',meta)
def render(code,arr):
 w,h,f=41,33,4
 a=gaussian_filter(arr,(0,.5,.5));l,u=np.percentile(a,[1,97]);out=Image.new('RGB',(9*(w*f+2),h*f+18))
 for z in range(9):
  im=Image.fromarray(np.uint8(np.clip((a[z]-l)/max(u-l,2),0,1)*255)).resize((w*f,h*f)).convert('RGB');d=ImageDraw.Draw(im)
  for x in range(0,41,5):
   d.line((x*f,0,x*f,2),fill='cyan')
   if x%10==0:d.text((x*f,0),str(x),fill='cyan')
  for y in range(0,33,5):
   d.line((0,y*f,3,y*f),fill='cyan')
   if y%10==0:d.text((0,y*f),str(y),fill='cyan')
  out.paste(im,(z*(w*f+2),0));ImageDraw.Draw(out).text((z*(w*f+2)+2,h*f),f'{code}  z={z}',fill='white')
 out.save(S/(code+'_blind.png'))
if __name__=='__main__':
 lock([P/'native_decisions.json',P/'reader_control.md',P/'panel.py',P/'registration.json'],'native_lock.json')
 generate()
