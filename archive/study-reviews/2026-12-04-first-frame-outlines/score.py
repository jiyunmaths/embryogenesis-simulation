from frames import *
import csv,gzip,itertools
from collections import Counter
sys.path.insert(0,str(OLD))
import observe
from phantoms import positions,lens,GEOMS,GAPS,AXES
from assay import inject
def checklock():
 for f in ['registration.json','native_lock.json','outline_lock.json']:
  reg=json.loads((P/f).read_text())
  for k,h in (reg['files'] if 'files' in reg else reg['hashes']).items():assert sha(P/k)==h
 receipt=json.loads((OLD/'registration.json').read_text())
 for k,h in receipt['code_and_protocol'].items():assert sha(OLD/k)==h
def write(name,rows):
 with (P/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def spatial(m):return np.argwhere(m).mean(axis=0)*SP
def measure(detected,mask,center,other,radius):
 iou=0.;err=None;near=False
 if detected is not None:
  inter=np.count_nonzero(detected&mask);iou=inter/np.count_nonzero(detected|mask)
  p=spatial(detected);err=float(np.linalg.norm(p-center));near=bool(np.linalg.norm(p-other)>err) if other is not None else True
 ok=bool(iou>=.2 and err is not None and err<=max(2,.4*radius) and near)
 return dict(hit=ok,iou=float(iou),distance=err,nearer=near)
def run(image,site,r,d,g,ax,sign):
 c=positions(site,r,d,g,ax,0);seeds=2*np.rint(c/2);win=observe.window(image.shape,seeds)
 inten=image[win];org=np.array([s.start for s in win]);c=c-org*SP;local=observe.local_seeds(seeds,win)
 geom=[lens(inten.shape,cc,r*sc,d*sc) for cc,sc in zip(c,np.cbrt(1+.35*sign*np.array([1,-1])))]
 frame=observe.segment(inject(inten,geom,.75));idd=[observe.choose(frame,seed) for seed in local]
 masks=[];det=[]
 for (sl,_,t),idx in zip(geom,idd):
  a=np.zeros(inten.shape,bool);a[sl]=t;masks.append(a);det.append((frame[0]==idx) if idx is not None else None)
 res=[measure(det[i],masks[i],c[i],c[1-i],r) for i in range(2)]
 hits=[x['hit'] for x in res];pair=all(hits) and idd[0]!=idd[1];assert not all(hits) or pair
 return res,bool(pair),(masks,det,org,c,idd,win)
def audit(m,det,org,cc,idd,w,ref,rec):
 # Transform the reader's masks from the blinded tile into detector coordinates.
 out=[];placement=np.array(rec['start'])-org
 for a in ref.astype(bool):
  if rec['fx']:a=a[:,:,::-1]
  if rec['fy']:a=a[:,::-1,:]
  v=np.zeros(m[0].shape,bool);coords=np.argwhere(a)+placement
  if len(coords):assert np.all(coords>=0) and np.all(coords<v.shape);v[tuple(coords.T)]=1
  out.append(v)
 rc=[spatial(v) if v.any() else None for v in out]
 match=[int(np.argmin(np.linalg.norm(cc-v,axis=1))) if v is not None else None for v in rc]
 rows=[]
 for j,i in enumerate(match):
  if i is None:continue
  refgood=measure(out[j],m[i],cc[i],cc[1-i],4)
  rad=np.sqrt(np.max(out[j].sum(axis=(1,2)))*SP[1]*SP[2]/np.pi);dr=measure(det[i],out[j],rc[j],rc[1-j],rad)
  rows.append(dict(side='LR'[j],planted_id=i+1,reference_matches_truth=refgood['hit'],reference_truth_iou=refgood['iou'],reference_truth_err=refgood['distance'],detector_matches_outline=dr['hit'],detector_outline_iou=dr['iou'],detector_outline_err=dr['distance']))
 assert len({i['planted_id'] for i in rows})==len(rows)
 return rows
def main():
 checklock();key=json.loads((S/'key.json').read_text());assert set(key)==set(IDS) and set(key.values())==set('JKLM')
 pk=json.loads((S/'panel_key.json').read_text());manual=np.load(P/'reader_masks.npz')
 # Archival check of both identities at t=0, without conditioning on rank.
 with gzip.open(D/'minute_trajectories.csv.gz','rt') as f:
  old={(i['embryo'],float(i['r']),float(i['d']),float(i['g']),i['axis'],int(i['site']),int(i['sign'])):i['valid_frames'].startswith('1') for i in csv.DictReader(f) if i['arm']=='cross'}
 assert len(old)==3168
 control=[];readers=[];full=[];verify=0
 for e in IDS:
  image=np.load(S/(key[e]+'_det.npy'))
  for r,d in GEOMS:
   for g,ax,site,sign in itertools.product(GAPS,AXES,range(6),[-1,1]):
    a,p,items=run(image,site,r,d,g,ax,sign);assert old[e,r,d,g,ax,site,sign]==p;verify+=1
    ids=items[-2];full.append(dict(embryo=e,r=r,d=d,g=g,axis=ax,site=site,sign=sign,A=a[0]['hit'],B=a[1]['hit'],pair=p,iou_A=a[0]['iou'],iou_B=a[1]['iou'],err_A=a[0]['distance'],err_B=a[1]['distance'],id_A=ids[0],id_B=ids[1],same_label=ids[0] is not None and ids[0]==ids[1]))
  for code,rec in pk.items():
   if rec['embryo']!=e:continue
   ann=manual[code];n=int(sum(bool(i.any()) for i in ann))
   if rec['added']:
    res,dp,items=run(image,rec['site'],4,8,2,'lateral',rec['sign']); rr=audit(*items,ann,rec)
    for v in rr:readers.append(dict(embryo=e,code=code,**v))
   else:dp=None;res=[];rr=[]
   control.append(dict(embryo=e,code=code,added=rec['added'],outlined=n,truth_matched=sum(t['reference_matches_truth'] for t in rr),detected_by_truth=sum(t['hit'] for t in res) if res else None,detected_pair_by_truth=dp,detected_by_outline=sum(t['reference_matches_truth'] and t['detector_matches_outline'] for t in rr),detected_pair_by_outline=bool(dp is not None and len(rr)==2 and all(t['reference_matches_truth'] and t['detector_matches_outline'] for t in rr))))
 assert verify==len(full)==3168
 write('known_mask_trials.csv',full);write('blind_panel.csv',control);write('reader_matches.csv',readers)
 dump(P/'key.json',key);dump(P/'panel_key.json',pk)
 native=json.loads((P/'native_decisions.json').read_text())
 by={}
 for e in IDS:
  rr=[v for v in full if v['embryo']==e];by[e]=dict(n=len(rr),A=sum(x['A'] for x in rr),B=sum(x['B'] for x in rr),larger=sum(x['A'] if x['sign']==1 else x['B'] for x in rr),smaller=sum(x['B'] if x['sign']==1 else x['A'] for x in rr),pair=sum(x['pair'] for x in rr),one=sum(x['A']!=x['B'] for x in rr),neither=sum(not (x['A'] or x['B']) for x in rr),native=native[key[e]])
 dump(P/'results.json',dict(first_frames=4,native_pairs_available=sum(len(z['accepted'])==2 for z in native.values()),native_sensitivity=None,per_embryo=by,prior_first_frame_pair_checks=verify,other_embryos_opened=[]))
 print({k:{p:v for p,v in r.items() if p!='native'} for k,r in by.items()});print(control)
if __name__=='__main__':main()
