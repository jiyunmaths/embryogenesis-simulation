"""Score independent integer reference labels in the 2x-binned anonymous first frame."""
from score import *
def native_score(arr,labels):
 assert arr.shape==(41,128,128) and labels.shape==(41,256,256)
 assert labels.dtype.kind in 'uib' and set(np.unique(labels))<={0,1,2}
 refs=[]
 for i in (1,2):
  a=labels==i
  if not a.any():continue
  # >= half lateral voxel occupied. Registered reader operates on actual sections, never interpolated in z.
  v=a.reshape(41,128,2,128,2).sum((2,4))>=2;assert v.any()
  refs.append((i,v,spatial(v)))
 if not refs:return dict(available=0,hits=None,pair=None,individual=[])
 refs.sort(key=lambda r:tuple(r[2][::-1]));cent=np.array([r[2] for r in refs]);seeds=np.rint(cent/2)*2;w=observe.window(arr.shape,seeds);org=np.array([s.start for s in w])*SP
 fr=observe.segment(arr[w]);ids=[observe.choose(fr,t) for t in observe.local_seeds(seeds,w)]
 records=[]
 for j,((label,v,c),idx) in enumerate(zip(refs,ids)):
  # Count full reference volume in IoU even when the crop clips a reference.
  det=np.zeros_like(v) if idx is not None else None
  if idx is not None:det[w]=fr[0]==idx
  other=cent[1-j] if len(refs)==2 else None
  rad=np.sqrt(v.sum(axis=(1,2)).max()*SP[1]*SP[2]/np.pi)
  rr=measure(det,v,c,other,rad)
  records.append(dict(label=label,pocket='AB'[j],index=idx,radius_um=float(rad),**rr))
 both=all(r['hit'] for r in records) and len(set(ids))==2 if len(refs)==2 else None
 return dict(available=len(refs),hits=sum(r['hit'] for r in records),pair=both,individual=records)
if __name__=='__main__':
 checklock();h=Path(sys.argv[1]);rr={}
 for c in 'JKLM':
  # Only anonymous calibration cases can enter.
  fn=h/(c+'_labels.tif');lab=tf.imread(fn);a=np.load(S/(c+'_det.npy'))
  rr[c]=native_score(a,lab)
 print(json.dumps(rr,indent=2))
