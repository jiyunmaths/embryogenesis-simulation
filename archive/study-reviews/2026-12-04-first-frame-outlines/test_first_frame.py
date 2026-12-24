import numpy as np
from native_score import native_score
def imgs(n=2,merge=False):
 z,y,x=np.indices((41,128,128));refs=[((z-18)/3)**2+((y-65)/6)**2+((x-h)/6)**2<=1 for h in (51,72)];a=np.full(z.shape,30,'f4');v=np.zeros(z.shape,'u1')
 for k,r in enumerate(refs[:n]): a[r]=2;v[r]=1+k
 if merge:a[17:20,64:67,50:73]=2
 return a,np.repeat(np.repeat(v,2,1),2,2)
def test_pair_singleton_no_reference_and_missing():
 a,v=imgs();r=native_score(a,v);assert r['hits']==2 and r['pair']
 a,v=imgs(1);r=native_score(a,v);assert r['hits']==1 and r['pair'] is None
 a,v=imgs(0);r=native_score(a,v);assert r['hits'] is None and r['pair'] is None
 a,v=imgs();a[:]=30;r=native_score(a,v);assert r['hits']==0 and r['pair']==False
def test_merged_and_wrong_geometry():
 a,v=imgs(merge=True);assert not native_score(a,v)['pair']
 a,v=imgs();missing=np.roll(v,32,axis=2);assert native_score(a,missing)['hits']==0
