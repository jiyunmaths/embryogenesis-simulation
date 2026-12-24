"""Conforming triangulation of the two existing wedge interfaces. No coarse transition cells."""
from collections import defaultdict
from itertools import combinations
from scipy.spatial import cKDTree
from make import *
from patches import F,E
cross=lambda x,y:x[...,0]*y[...,1]-x[...,1]*y[...,0]
def intersect(p,q):
    a=np.roll(p,-1,0)-p;b=np.roll(q,-1,0)-q
    def inside(x,c,e):
        sig=np.sign(cross(e[0],e[1]))
        return (sig*cross(e[None],x[:,None]-c[None])>=-4e-12*np.linalg.norm(e,axis=1)[None]).all(1)
    a0=list(p[inside(p,q,b)])+list(q[inside(q,p,a)])
    d=q[None,:]-p[:,None];den=cross(a[:,None],b[None,:]);ok=abs(den)>3e-13*(np.linalg.norm(a,axis=1)[:,None]*np.linalg.norm(b,axis=1)[None,:])
    aa=np.divide(cross(d,b[None]),den,out=np.full((3,3),3.),where=ok);bb=np.divide(cross(d,a[:,None]),den,out=np.full((3,3),3.),where=ok)
    v=(aa>=-1e-10)&(aa<=1+1e-10)&(bb>=-1e-10)&(bb<=1+1e-10);r,s=np.where(v)
    return a0+list(p[r]+aa[r,s,None]*a[r])
def setup(S):
    p=json.loads((PRE/'patches.json').read_text());roof=[q for q in p if 'roof' in q['name']]
    data=[load(f) for f in [PRE/'r2_mesh.npz',WALL/'n10_mesh.npz']]
    (x,t),(y,u)=data;d,i=cKDTree(x).query(y);uok=d<2e-13;ib=i.copy();ib[~uok]=len(x)+np.arange((~uok).sum());assert len(np.unique(ib))==len(y)
    xyz=[*x,*y[~uok]]; cells=[t,ib[u]];maps=[np.arange(len(x)),ib];masks=[fractions(x,t,roof)[1] for x,t in data]
    face_sub=[{},{}];edge_sub=[{},{}];records=[]
    for en,pp in enumerate(roof,1):
        faces=[];UV={};uvlookup=defaultdict(list); source=[]
        verts=np.array(pp['vertices']);a=verts[np.argmax(abs(verts[:,2]))];tip=verts[np.argmin(abs(verts[:,0]))]
        def uv_id(uv,id0=None):
            k=np.floor(uv*1e9).astype(int)
            for i0 in [-1,0,1]:
                for j0 in [-1,0,1]:
                    for h in uvlookup.get((k[0]+i0,k[1]+j0),()):
                        if max(abs(UV[h]-uv))<3e-11:
                            if id0 is not None:assert id0==h
                            return h
            h=len(xyz) if id0 is None else int(id0)
            if id0 is None:
                xy=uv[0]*tip+(1-uv[0])*a;xy[2]=a[2]*uv[1];xyz.append(xy)
            UV[h]=uv.copy();uvlookup[tuple(k)].append(h);return h
        for (pts,c),mp,m in zip(data,maps,masks):
            f=surface(pts,c[m==en])[0];l,at,z=coords(pts,pp);face=f[(abs(l-at)[f].max(1)<1e-8)]
            uv=np.column_stack([1-at,z]); ids=np.unique(face)
            for v in ids:uv_id(uv[v],mp[v])
            faces.append(mp[face]);source.append(uv[face])
        pa,pb=source;fa,fb=faces;lo,hi=pb.min(1),pb.max(1);area_check=[np.zeros(len(xx)) for xx in faces]
        parts=[defaultdict(list),defaultdict(list)]
        for j,U in enumerate(pa):
            ii=np.flatnonzero(((hi>=U.min(0)-1e-10)&(lo<=U.max(0)+1e-10)).all(1))
            for k in ii:
                V=pb[k];vv=intersect(U,V)
                if len(vv)<3:continue
                ids=np.array(sorted(set(uv_id(v) for v in vv)));xy=np.array([UV[i] for i in ids])
                if len(ids)<3:continue
                mid=xy.mean(0);o=np.argsort(np.arctan2((xy-mid)[:,1],(xy-mid)[:,0]));xy=xy[o];ids=ids[o]
                ar=cross(xy-mid,np.roll(xy,-1,0)-mid).sum()/2
                if ar<1e-14:continue
                area_check[0][j]+=ar;area_check[1][k]+=ar
                if len(ids)==3:tri=[ids]
                else:
                    h=uv_id(mid);tri=np.column_stack([np.full(len(ids),h),ids,np.roll(ids,-1)])
                parts[0][j].extend(tri);parts[1][k].extend(tri)
        for route in [0,1]:
            z=source[route];aa=abs(cross(z[:,1]-z[:,0],z[:,2]-z[:,0]))*.5
            assert max(abs(area_check[route]-aa)/aa)<1e-6,(en,route,max(abs(area_check[route]-aa)/aa))
            for k,f in enumerate(faces[route]):
                key=tuple(sorted(f));tr=np.array(parts[route][k]);assert len(tr)>0
                if len(tr)>1:face_sub[route][key]=tr
                nodes=np.unique(tr);U=np.array([UV[i] for i in nodes])
                for aa0,bb0 in combinations(f.tolist(),2):
                    a0,b0=sorted((aa0,bb0));start=UV[a0];dif=UV[b0]-start;norm=np.linalg.norm(dif);l=(U-start)@dif/(norm*norm)
                    on=(abs(cross(U-start,dif))<6e-11*norm)&(l>=-1e-7)&(l<=1+1e-7)
                    if on.sum()>2:
                        ee=tuple(nodes[on][np.argsort(l[on])]);assert ee[0]==a0 and ee[-1]==b0
                        key0=(a0,b0);assert edge_sub[route].get(key0,ee)==ee;edge_sub[route][key0]=ee
        print('overlay',en,[len(f) for f in faces],sum(map(len,parts[0].values())),flush=True)
        records.append(dict(side=en,original_faces=[len(f) for f in faces],overlay_faces=sum(map(len,parts[0].values()))))
    return xyz,cells,masks,face_sub,edge_sub,records
def refine(xyz,t,mark,fs,es):
    base=len(xyz); ent=np.array(list(es),int);enum=ent[:,0]*base+ent[:,1];vv=np.sort(t[:,E],axis=2).astype(np.int64)
    has=np.isin(vv[:,:,0]*base+vv[:,:,1],enum);active=has.any(1)
    # A polygon may split a face at interior points only. Include its adjacent cells too.
    def tk(T):return np.ascontiguousarray(np.sort(T,axis=1),dtype=np.int64).view(np.dtype((np.void,24))).ravel()
    active|=np.isin(tk(t[:,F].reshape(-1,3)),tk(np.array(list(fs),int))).reshape(-1,4).any(1)
    face_extra={}; kids=[];mm=[]
    def center(ids):j=len(xyz);xyz.append(np.array([xyz[v] for v in ids]).mean(0));return j
    def face(f):
        f=tuple(sorted(f))
        if f in fs:return fs[f]
        if f in face_extra:return face_extra[f]
        a,b,c=f;e=[es.get((a,b),(a,b)),es.get((b,c),(b,c)),es.get((a,c),(a,c))[::-1]];q=[i for i in range(3) if len(e[i])>2]
        if not q:return [f]
        if len(q)==1:
            ii=q[0];other=[c,a,b][ii];out=[[j,k,other] for j,k in zip(e[ii][:-1],e[ii][1:])]
        else:
            h=center(f);out=[[h,j,k] for ee in e for j,k in zip(ee[:-1],ee[1:])]
        face_extra[f]=out;return out
    for n in np.flatnonzero(active):
        v=t[n]; faces=[tuple(sorted(f)) for f in v[F]];special=[i for i,f in enumerate(faces) if f in fs]
        edges={tuple(i) for i in vv[n,has[n]]}
        cand=([i for i,f in enumerate(faces) if all(set(e)<=set(f) for e in edges)] if len(special)==0 else
              [i for i in special if all(set(e)<=set(faces[i]) for e in edges)] if len(special)==1 else [])
        if cand:
            j=cand[0];h=v[3-j];out=[[h,*abc] for abc in face(faces[j])]
        else:
            h=center(v);out=[[h,*abc] for f in faces for abc in face(f)]
        kids.extend(out);mm.extend([mark[n]]*len(out))
    return np.vstack([t[~active],kids]),np.r_[mark[~active],np.array(mm)]
def main(S):
    S.mkdir(exist_ok=True);z=np.load(WALL/'n1_mesh.npz');xyz,T,M,fs,es,records=setup(S);res=[refine(xyz,t,m,f,e) for t,m,f,e in zip(T,M,fs,es)]
    (ta,ma),(tb,mb)=res;X=np.asarray(xyz); ref=geom(z)
    print('post counts',len(ta),len(tb),flush=True)
    for name,t in [('ra',ta),('rb',tb),('rh',np.vstack([ta[ma>0],tb[mb==0]]))]:
        used,ix=np.unique(t,return_inverse=True);x=X[used];t=ix.reshape(t.shape).astype('int32');v=x[t]
        vol=np.linalg.det(v[:,1:]-v[:,:1])/6;assert np.min(abs(vol))>0
        t[vol<0]=t[vol<0][:,[1,0,2,3]]
        g=geom(dict(points=x,cells=t));print(name,g,flush=True)
        assert g['components']==1
        for k in ['surface','volume','port']:np.testing.assert_allclose(g[k],ref[k],rtol=1e-9,atol=0)
        np.savez_compressed(S/f'{name}_mesh.npz',points=x,cells=t,**{k:z[k] for k in ['xstations','volume','path','components']})
        write(S/(name+'_construction.json'),dict(geometry=g,tetra=len(t),interface=records,local_R2_overlay=int((ma>0).sum()),local_joint_overlay=int((mb>0).sum())))
    (S/'patches.json').write_bytes((PRE/'patches.json').read_bytes())
if __name__=='__main__':main(Path(sys.argv[1]))
