"""Exact patch-volume graft. Joint-background transition faces are shared globally."""
from pathlib import Path
import sys, json, itertools
from collections import defaultdict
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'2026-12-04-transverse-lip'))
from patches import F,E,surface,radial
from meshes import A,WALL,valid,fractions,coords
from study import geom,write
PRE=A/'blastocyst-transverse-lip-v1'
def load(z):
    q=np.load(z);return q['points'],q['cells']
def inside(X,P):
    b=(X-P[0])@np.linalg.inv(P[1:]-P[0])
    return np.c_[1-b.sum(1),b]
def prep(S,strip=None):
    src={str(d/f):valid(d,f) for d,f in [(PRE,'r2_mesh.npz'),(WALL,'n10_mesh.npz'),(WALL,'n1_mesh.npz'),(PRE,'patches.json'),(PRE,'r2_flow.json'),(PRE,'r2_wall.json'),(WALL,'n10_wall.json'),(WALL,'n10_flow.json')]}
    write(S/'sources.json',src);p=json.loads((PRE/'patches.json').read_text());write(S/'patches.json',p)
    roof=[i for i in p if 'roof' in i['name']]
    z=np.load(WALL/'n1_mesh.npz');X,T=z['points'],z['cells'];_,tags=fractions(X,T,roof)
    kcore=tags>0
    if strip is not None:
        c=X[T].mean(1)
        for end in [-1,1]:
            kcore|=(1-end*c[:,0]<1/18-1e-12)&(radial(X,c,end)>strip/36)
    near=np.isin(T,np.unique(T[kcore])).any(1)&~kcore
    # Vertex-star collar means that prescribed inside/outside interfaces never share an original edge.
    adj=defaultdict(list)
    for j,t in enumerate(T):
        for f in t[F]:adj[tuple(sorted(f))].append(j)
    reg=np.where(kcore,2,np.where(near,1,0)); lookup={}; zone=np.flatnonzero(near)
    print('original tetra by region',np.bincount(reg),flush=True)
    for which,path in [('a',PRE/'r2_mesh.npz'),('b',WALL/'n10_mesh.npz')]:
        x,t=load(path);c=x[t].mean(1); _,tag=fractions(x,t,roof)
        mapping=np.full(len(t),-1); parentfac={};barys={}
        for j in (np.r_[zone,np.flatnonzero(kcore & (tags==0))] if strip is not None else zone):
            P=X[T[j]]; mask=((c>=P.min(0)-1e-12)&(c<=P.max(0)+1e-12)).all(1);sel=np.flatnonzero(mask)
            ii=sel[(inside(c[sel],P).min(1)>=-1e-9)]
            assert (mapping[ii]<0).all() and not tag[ii].any() and len(ii)>0
            if kcore[j]:
                tag[ii]=3
                continue
            mapping[ii]=j
            ids=np.unique(t[ii]);bary=inside(x[ids],P);assert bary.min()>-2e-8
            vf,_,_,_,_=surface(x,t[ii]);bf=bary[np.searchsorted(ids,vf)]
            for k,keep in enumerate(F):
                opp=3-k;good=(abs(bf[:,:,opp]).max(1)<1e-8);key=tuple(sorted(T[j,keep]))
                if key not in parentfac:parentfac[key]=vf[good]
                assert good.any()
            barys[j]=(ids,bary)
        lookup[which]=(x,t,tag,mapping,parentfac,barys)
    return z,X,T,roof,reg,adj,lookup,zone
def build(S,role,stuff,thin=False):
    z,X,T,roof,reg,adj,L,zone=stuff
    xa,ta,tag,_,fa,ba=L[role];xb,tb,tagb,mb,fb,bb=L['b'];D={};points=[]
    # Look up exact coordinates on either archived mesh using a canonical identifier. All inherited
    # n10 coordinates share at most roundoff with R2. Check minimum separation on quantized joins.
    def add(v):
        k=tuple(np.round(v,13))
        if k not in D:D[k]=len(points);points.append(v)
        else:assert np.max(np.abs(points[D[k]]-v))<2e-13
        return D[k]
    def mapv(x):return np.array([add(v) for v in x],int)
    ia,ib=mapv(xa),mapv(xb);base=mapv(X)
    subA=ia[ta[tag>0]];far=ib[tb[(mb<0)&(tagb==0)]]
    origCore=set(tuple(sorted(e)) for e in T[reg==2][:,E].reshape(-1,2))
    ecache={};fcache={}; stats=defaultdict(int)
    def edge(key,j):
        if key in ecache:return ecache[key]
        froma=key in origCore
        ids,b=(ba if froma else bb)[j];mask=np.ones(len(b),bool)
        for q,parent in enumerate(T[j]):
            if parent not in key:mask&=abs(b[:,q])<1e-8
        typ=ia if froma else ib
        ids=ids[mask][np.argsort(b[mask,list(T[j]).index(key[1])])]
        out=tuple(typ[ids]);assert out[0]==base[key[0]] and out[-1]==base[key[1]]
        ecache[key]=out;return out
    def face(key,j):
        if key in fcache:return fcache[key]
        nbr=adj[key];orig=ia[fa[key]] if any(reg[i]==2 for i in nbr) else ib[fb[key]]
        all_edges=[edge(tuple(e),j) for e in itertools.combinations(key,2)]
        # Preserve host interface exactly whenever it already matches the prescribed boundary.
        ee=np.unique(np.sort(orig[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),1),axis=0,return_counts=True)
        ext=ee[0][ee[1]==1];req=np.sort(np.vstack([np.column_stack([e[:-1],e[1:]]) for e in all_edges]),axis=1)
        if set(map(tuple,ext))==set(map(tuple,req)):
            out=orig;stats['preserved_faces']+=1
        else:
            assert all(reg[i]==1 for i in nbr)
            if thin:
                from shell import improve
                out=improve(orig,req,points,X[list(key)])
            else:
                mid=add(X[list(key)].mean(0));out=np.column_stack([np.full(len(req),mid),req])
            stats['rebuilt_faces']+=1
        fcache[key]=out;return out
    collar=[]
    for j in zone:
        ids=T[j]; sides=[face(tuple(sorted(f)),j) for f in ids[F]]
        # A controlled common transition procedure. Uniform replay uses the same centroid fans
        # on exactly the same original tetrahedra (independent of whether faces happened to match).
        if thin:
            from shell import shell
            orig=[ib[fb[tuple(sorted(f))]] for f in ids[F]]
            collar.append(shell(j,ids,X[ids],sides,orig,tb[mb==j],xb,ib,points,add))
        else:
            mid=add(X[ids].mean(0)); ss=np.vstack(sides);collar.append(np.column_stack([np.full(len(ss),mid),ss]))
    C=np.vstack(collar);out=np.vstack([subA,C,far]);used,outidx=np.unique(out,return_inverse=True);out=outidx.reshape(out.shape).astype(np.int32)
    xx=np.array(points)[used]; pp=xx[out];vol=np.linalg.det(pp[:,1:]-pp[:,:1])/6
    assert np.min(abs(vol))>0
    out[vol<0]=out[vol<0][:,[1,0,2,3]]
    outname='r1' if role=='a' else 'r0'
    data={k:z[k] for k in ['xstations','path','components','volume']}
    np.savez_compressed(S/(outname+'_mesh.npz'),points=xx,cells=out,**data)
    ref=geom(z);g=geom(dict(points=xx,cells=out)); assert g['components']==1
    for k in ['surface','volume','port']:np.testing.assert_allclose(g[k],ref[k],atol=0,rtol=1e-9)
    res,tagnew=fractions(xx,out,roof)
    assert np.array_equal(tagnew[:len(subA)]>0,tag[tag>0]<3) and (tagnew[len(subA):]==0).all()
    # Point-for-point and connectivity equality in local element order (allows positive orientation).
    err=abs(xx[out[:len(subA)]]-xa[ta[tag>0]]).max()
    assert err<2e-13,err
    write(S/(outname+'_construction.json'),dict(local_source=role,local=len(subA),collar=len(C),far=len(far),tetra=len(out),geometry=g,res=res,local_node_error=float(err),**stats))
    print(outname,len(out),g,dict(stats),flush=True)
if __name__=='__main__':
    S=Path(sys.argv[1]);S.mkdir(exist_ok=True);s=prep(S,int(sys.argv[2]) if len(sys.argv)>2 and sys.argv[2].isnumeric() else None)
    for r in ['b','a']:build(S,r,s,'--thin' in sys.argv)
