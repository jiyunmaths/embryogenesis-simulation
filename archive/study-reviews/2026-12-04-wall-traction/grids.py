"""Conforming subdivisions of tetrahedra in the complete thickness at both ports."""
from functools import lru_cache
from itertools import product,permutations,combinations
from math import gcd
from pathlib import Path
import json,sys
import numpy as np
from patches import radial,F,E,surface
@lru_cache(None)
def template(d,n):
    w=lambda a:tuple(int(b-c) for b,c in zip((n,*a),(*a,0)))
    sims=[]
    for v in product(range(n),repeat=d):
        if tuple(sorted(v,reverse=True))!=v:continue
        for order in permutations(range(d)):
            a=list(v); chain=[w(a)]
            for j in order:a[j]+=1;chain.append(w(a))
            if all(min(b)>=0 for b in chain):sims.append(tuple(chain))
    assert len(sims)==n**d
    return sims
def make(S,n):
    source=np.load(S/'source_mesh.npz');x,t=source['points'],source['cells']
    v=x[t];c=v.mean(1);core=np.zeros(len(t),bool)
    for end in [-1,1]:
        frac=radial(x,c,end);core|=(1-end*c[:,0]<1/18-1e-12)&(frac>33/36)&(frac<1+1e-12)
    edges={tuple(sorted(e)) for e in t[core][:,E].reshape(-1,2).tolist()}
    pts=x.tolist();lookup={((i,1),):i for i in range(len(pts))};cells=[]
    def node(ids,weights):
        pairs=[(i,j) for i,j in zip(ids,weights) if j];div=gcd(*(j for _,j in pairs))
        key=tuple((i,j//div) for i,j in pairs);K=lookup.get(key)
        if K is None:
            K=len(pts);lookup[key]=K
            pts.append(np.average(x[[k for k,j in key]],axis=0,weights=[j for k,j in key]).tolist())
        return K
    def lattice(ids):
        temp=template(len(ids)-1,n); lut={w:node(ids,w) for w in set(w for s in temp for w in s)}
        return [tuple(lut[w] for w in s) for s in temp]
    @lru_cache(None)
    def face(ids):
        pairs=list(combinations(ids,2));num=sum(e in edges for e in pairs)
        if num==3:return lattice(ids)
        if num==0:return [ids]
        center=node(ids,(1,1,1));out=[]
        for e in pairs:
            nb=n if e in edges else 1
            v=[node(e,(nb-k,k)) for k in range(nb+1)]
            out+=[(center,i,j) for i,j in zip(v,v[1:])]
        return out
    for tri in t.tolist():
        ids=tuple(sorted(tri));m=sum(e in edges for e in combinations(ids,2))
        if m==6:cells.extend(lattice(ids))
        elif m==0:cells.append(tri)
        else:
            center=node(ids,(1,1,1,1))
            for f in combinations(ids,3):cells.extend((center,*s) for s in face(f))
    X,T=np.array(pts),np.asarray(cells,dtype=t.dtype);vv=X[T]
    det=np.linalg.det(vv[:,1:]-vv[:,:1]);assert (abs(det)>0).all()
    T[det<0]=T[det<0][:,[1,0,2,3]]
    assert abs(abs(det).sum()/6/float(source['volume'])-1)<1e-9
    if len(T)<=210000:np.savez_compressed(S/f'n{n}_mesh.npz',points=X,cells=T,xstations=source['xstations'],volume=source['volume'],path=source['path'],components=source['components'])
    return dict(factor=n,tetra=len(T),core_parent_tetra=int(core.sum()),number_core_subcells=int(core.sum())*n**3,stored=len(T)<=210000)
if __name__=='__main__':
    S=Path(sys.argv[1])
    for n in map(int,sys.argv[2:]):
        r=make(S,n);print(r,flush=True);(S/f'n{n}_grid.json').write_text(json.dumps(r,indent=2)+'\n')
