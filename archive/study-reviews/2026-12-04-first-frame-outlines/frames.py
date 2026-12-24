from pathlib import Path
import numpy as np, json,sys,hashlib,secrets
import tifffile as tf
from scipy.ndimage import gaussian_filter
from PIL import Image,ImageDraw,ImageFont
P=Path(__file__).resolve().parent
OLD=P.parent/'2026-12-04-paired-pocket-observation'
B=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
D=B/'blastocyst-paired-pocket-observation-v1'
S=Path('/tmp/cal4-first-outlines')
IDS={'200907_e4':'20200907_210503_21','200909_e1':'20200910_002448_30','200909_e2':'20200909_205958_31','200909_e3':'20200910_020508_30'}
DX=.693333333333332
SP=np.array([2.,DX,DX])
def sha(p):
 with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def dump(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')
def setup():
 reg=json.loads((OLD/'frozen_observation_rule.json').read_text());assert not reg['release_for_one_minute']
 assert sha(OLD/'observe.py')==reg['rule_files']['observe.py']
 assert sha(D/'minute_inputs.json')==reg['input_manifests']['minute']
 m=[v for v in json.loads((D/'minute_inputs.json').read_text()) if v['minutes']==0];assert {x['embryo'] for x in m}==set(IDS) and len(m)==4
 if not (S/'key.json').exists():
  codes=['J','K','L','M'];secrets.SystemRandom().shuffle(codes);dump(S/'key.json',dict(zip(IDS,codes)))
 key=json.loads((S/'key.json').read_text())
 for row in m:
  e=row['embryo'];f=Path(row['path'])
  parent=B/'blastocyst-first-tests-v1/movie' if e=='200907_e4' else B/'blastocyst-september-screen-v1/raw'/e
  assert f==parent/(IDS[e]+'__t0001_Channel_1.tif') and sha(f)==row['sha256']
  with tf.TiffFile(f) as t:
   assert len(t.pages)==41
   hi=[];det=[]
   for page in t.pages:
    a=page.asarray();assert a.shape==(1024,1024);b=a.reshape(256,4,256,4).mean((1,3),dtype='f4');bg=np.median(np.column_stack([b[:,:30],b[:,-30:]]),axis=1);det.append((b-bg[:,None])[64:192,64:192])
    v=a.reshape(512,2,512,2).mean((1,3),dtype='f4');bg=np.median(np.column_stack([v[:,:60],v[:,-60:]]),axis=1);hi.append((v-bg[:,None])[128:384,128:384])
  np.save(S/(key[e]+'.npy'),np.array(hi));fn=S/(key[e]+'_det.npy');np.save(fn,np.array(det));assert sha(fn)==row['array_sha256']
def gray(a):
 # Identical transformation within an atlas, preserving the original z axis.
 a=gaussian_filter(a,(0,1.0,1.0));return np.uint8(np.clip(np.arcsinh(np.maximum(0,a)/1.5)/np.arcsinh(max(4,np.percentile(a,99.1))/1.5),0,1)*255)
def atlas(code,zs=None,box=(0,0,256,256),scale=1,out=None,grid=False):
 a=gray(np.load(S/(code+'.npy')));zs=list(range(0,41,2)) if zs is None else zs
 x0,y0,x1,y1=box;w=(x1-x0)*scale;h=(y1-y0)*scale
 ncol=min(6,len(zs));outim=Image.new('RGB',((w+2)*ncol,(h+20)*((len(zs)+ncol-1)//ncol)))
 for i,z in enumerate(zs):
  im=Image.fromarray(a[z,y0:y1,x0:x1]).resize((w,h)).convert('RGB');d=ImageDraw.Draw(im)
  if grid:
   for xx in range(((x0+9)//10)*10,x1,10):
    d.line(((xx-x0)*scale,0,(xx-x0)*scale,4),fill='cyan');d.text(((xx-x0)*scale,4),str(xx),fill='cyan')
   for yy in range(((y0+9)//10)*10,y1,10):
    d.line((0,(yy-y0)*scale,4,(yy-y0)*scale),fill='cyan');d.text((2,(yy-y0)*scale),str(yy),fill='cyan')
  x=i%ncol*(w+2);y=i//ncol*(h+20);outim.paste(im,(x,y));ImageDraw.Draw(outim).text((x+4,y+h+2),f'{code}  z={z}   x{x0} y{y0}',fill='white')
 outim.save(out if out else S/(code+'_atlas.jpg'))
if __name__=='__main__':
 setup()
 for c in 'JKLM':atlas(c)
