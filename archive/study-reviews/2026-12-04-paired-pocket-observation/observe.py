"""Observation only. Nothing here reads injected objects, expected ranks or movie labels."""
import numpy as np
from scipy import ndimage as nd
from prepare import SP
from itertools import product
STRUCT=np.ones((3,3,3),bool)
def window(shape,seeds):
    pad=np.array([12,15,15]);seeds=np.asarray(seeds)
    return tuple(slice(max(0,int(np.floor(v))),min(int(n),int(np.ceil(w))+1)) for n,v,w in zip(shape,(seeds.min(0)-pad)/SP,(seeds.max(0)+pad)/SP))
def local_seeds(seeds,w):return np.array(seeds)-np.array([s.start for s in w])*SP
def segment(im):
    sm=nd.gaussian_filter(im,(0,.65,.65))
    # Same fixed sparse lattice for reference intensities in every movie.
    ref=np.quantile(sm[:,::3,::3],.75,axis=(1,2))
    lab,n=nd.label(sm<(.5*np.maximum(2,ref))[:,None,None],STRUCT)
    if not n:return lab,{}
    border=np.unique(np.concatenate([f.flatten() for f in (lab[0],lab[-1],lab[:,0],lab[:,-1],lab[:,:,0],lab[:,:,-1])]))
    counts=np.bincount(lab.ravel());ok=counts*SP.prod()>=5;ok[border]=False;ok[0]=False
    box=nd.find_objects(lab);info={}
    for i in np.flatnonzero(ok):
        b=box[i-1]
        if b[0].stop-b[0].start<2:continue
        ix=np.nonzero(lab[b]==i);c=(np.array([a.mean() for a in ix])+[s.start for s in b])*SP
        info[int(i)]=(int(counts[i]),c)
    return lab,info
def choose(frame,seed):
    lab,info=frame;ix=np.rint(seed/SP).astype(int)
    if np.any(ix<0) or np.any(ix>=lab.shape):return None
    j=int(lab[tuple(ix)])
    if j in info:return j
    hits=[i for i,(n,c) in info.items() if np.linalg.norm(c-seed)<=2]
    return hits[0] if len(hits)==1 else None
def candidates(prev,curr,i):
    a,ap=prev;b,bp=curr;ct=ap[i][0];ids,counts=np.unique(b[a==i],return_counts=True)
    return [int(j) for j,n in zip(ids,counts) if j in bp and n>=.30*min(ct,bp[j][0]) and n>=.10*(ct+bp[j][0]-n)]
def lead(v):
    a,b=v
    return 1 if a>=1.1*b else -1 if b>=1.1*a else 0
def brackets(vol):
    ss=[lead(v) for v in vol]
    if not ss or not ss[0]:return []
    last=0;cur=ss[0];out=[]
    for j in range(1,len(ss)):
        if ss[j]==cur:last=j
        elif ss[j]==-cur and j+1<len(ss) and ss[j+1]==ss[j]:
            out.append((last,j,ss[j]));cur=ss[j];last=j
    return out
def track(frames,seeds):
    ids=[choose(frames[0],s) for s in seeds];tr=[];vol=[];cen=[]
    if None in ids or len(set(ids))!=2:return tr,vol,cen,'initial_missing_or_merged'
    for j,fr in enumerate(frames):
        if j:
            nxt=[]
            for i in ids:
                L=candidates(frames[j-1],fr,i)
                if len(L)!=1 or candidates(fr,frames[j-1],L[0])!=[i]:return tr,vol,cen,'lost_or_ambiguous_link'
                nxt.append(L[0])
            if nxt[0]==nxt[1]:return tr,vol,cen,'merged'
            ids=nxt
        tr.append(tuple(ids));vol.append(tuple(fr[1][i][0]*SP.prod() for i in ids));cen.append([fr[1][i][1] for i in ids])
    return tr,vol,cen,'complete'
