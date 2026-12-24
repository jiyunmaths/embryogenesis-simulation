"""Nested transverse plane cuts in the two exact triangular end wedges."""
from pathlib import Path
import sys,json,itertools,hashlib,shutil
import numpy as np
from patches import E,post,match,surface
A=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
BASE=A/'blastocyst-axial-slit-v1';WALL=A/'blastocyst-wall-traction-v1'
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def valid(source,rel):
    sums={s.split(maxsplit=1)[1].strip().removeprefix('./'):s.split()[0] for s in (source/'SHA256SUMS').read_text().splitlines()};h=sha(source/rel); assert h==sums[rel];return h
def setup(S):
    rec={}
    for folder,rel,dst in [(BASE,'level5_mesh.npz','r0_mesh.npz'),(BASE,'level5_fields.npz','r0_fields.npz'),(BASE,'level5_flow.json','r0_flow.json'),(WALL,'replay/level5_reaction.npz','r0_reaction.npz'),(WALL,'patches.json','all_patches.json')]:
        rec[str(folder/rel)]=valid(folder,rel);shutil.copyfile(folder/rel,S/dst)
    assert sha(S/'r0_mesh.npz')=='8ef35305363aba74a61ace7a88135ca39f5df05097461a6f84828d2d3dd21ae1'
    p=[i for i in json.loads((S/'all_patches.json').read_text()) if i['name'].endswith('outer-edge')];assert len(p)==4
    (S/'patches.json').write_text(json.dumps(p,indent=1)+'\n');(S/'sources.json').write_text(json.dumps(rec,indent=1)+'\n')
    return p
def coords(x,p):
    a=np.array(p['vertices']);a=a[np.argsort(-abs(a[:,2]))];open_=a[0];tip=a[np.argmin(abs(a[:,0]))];outer=next(v for v in a[1:] if abs(v[0])==1)
    # lambda is the barycentric weight at the open corner; at is axial weight at the port.
    ab=np.array([open_[:2]-outer[:2],tip[:2]-outer[:2]]);lam,ax=((x[:,:2]-outer[:2])@np.linalg.inv(ab)).T
    return lam,1.-ax,x[:,2]/open_[2]
def fractions(x,t,patch):
    data=[]
    for side,p in enumerate(patch,1):
        l,a,z=coords(x,p);inside=(l[t].min(1)>=-1e-9)&((a-l)[t].min(1)>=-1e-9)&((1-a)[t].min(1)>=-1e-9)
        tt=t[inside];assert len(tt)
        assert np.max((abs(z)-l)[tt])<1e-9
        w=np.divide(l,a,out=np.full_like(l,np.nan),where=abs(a)>1e-9)
        h=.5+.5*np.divide(z,l,out=np.full_like(l,np.nan),where=abs(l)>1e-9)
        spans=[np.nanmax(v[tt],axis=1)-np.nanmin(v[tt],axis=1) for v in [w,h]]
        data.append(dict(cells=len(tt),width_max=float(spans[0].max()),depth_max=float(spans[1].max())))
        if side==1:marks=np.zeros(len(t),np.int8)
        assert not marks[inside].any(); marks[inside]=side
    return data,marks
def cut(x,t,m,side,values):
    vals=values;tol=2e-10;vv=vals[t];cross=(vv.min(1)<-tol)&(vv.max(1)>tol); idx=np.flatnonzero(cross);tt=t[idx]; core=tt[m[idx]==side]
    if not len(core):return x,t,m,0
    ea=core[:,E].reshape(-1,2);a,b=ea.T;vm=vals[a];vp=vals[b];ok=((vm< -tol)&(vp>tol))|((vp< -tol)&(vm>tol))
    edges=np.unique(np.sort(ea[ok],axis=1),axis=0);a,b=edges.T; frac=vals[a]/(vals[a]-vals[b]);assert np.all((frac>0)&(frac<1))
    n=len(x);points=x[a]+frac[:,None]*(x[b]-x[a]); keys=a.astype(np.int64)*n+b
    # Delaunay shape is not assumed. Longest original intersected edge first, with global ties.
    order=np.argsort(-np.linalg.norm(x[a]-x[b],axis=1),kind='stable');priority=np.zeros(len(order),int);priority[order]=np.arange(len(order))
    ea=np.sort(tt[:,E],axis=2); ekeys=ea[:,:,0].astype(np.int64)*n+ea[:,:,1]
    ks=np.searchsorted(keys,ekeys);ks=np.minimum(ks,len(keys)-1); use=keys[ks]==ekeys
    affected=np.flatnonzero(use.any(1)); stay=np.ones(len(t),bool);stay[idx[affected]]=False; ch=[]; tags=[]
    for j in affected:
        ids=ks[j,use[j]];kids=[tuple(tt[j].tolist())]
        for ei in ids[np.argsort(priority[ids])]:
            a,b=edges[ei];v=n+ei;new=[]
            for cell in kids:
                if a in cell and b in cell:
                    ca=list(cell);cb=list(cell);ca[ca.index(a)]=v;cb[cb.index(b)]=v;new.extend([ca,cb])
                else:new.append(cell)
            kids=new
        ch.extend(kids); tags.extend([m[idx[j]]]*len(kids))
    return np.vstack([x,points]),np.vstack([t[stay],np.asarray(ch,dtype=t.dtype)]),np.r_[m[stay],np.asarray(tags,dtype=m.dtype)],len(edges)
def make(S):
    p=setup(S);roof=[i for i in p if '-roof-' in i['name']]
    z=np.load(S/'r0_mesh.npz');x,t=z['points'],z['cells'];data,m=fractions(x,t,roof)
    (S/'r0_resolution.json').write_text(json.dumps(data,indent=1)+'\n')
    corepoints=np.zeros(len(x),bool);corepoints[t[m>0]]=True;active=corepoints[t].any(1)
    fixed=t[~active];t=t[active];m=m[active];print('start',len(fixed),len(t),data,flush=True)
    applied=set()
    for r,(nw,nh) in enumerate([(2,12),(4,24),(8,48)],1):
        cuts=[]
        for label,k in [('width',nw),('depth',nh)]:
            for j in range(1,k):
                f=j/k;ident=(label,f)
                if ident in applied:continue
                applied.add(ident)
                for side,patch in enumerate(roof,1):
                    l,a,zn=coords(x,patch)
                    val=l-f*a if label=='width' else zn-(2*f-1)*l
                    x,t,m,ne=cut(x,t,m,side,val);cuts.append([label,f,side,ne])
                if len(t)+len(fixed)>650000:
                    (S/f'r{r}_budget.json').write_text(json.dumps(dict(tetra_so_far=len(t)+len(fixed),target=[nw,nh],completed=False),indent=2)+'\n');return
        T=np.vstack([fixed,t]);vv=x[T];vol=np.linalg.det(vv[:,1:]-vv[:,:1])/6
        assert min(vol)>0 and abs(vol.sum()/float(z['volume'])-1)<1e-10,(r,min(vol))
        data,mask=fractions(x,T,roof)
        for g in data:
            assert g['width_max']<=1/nw+1e-7 and g['depth_max']<=1/nh+1e-7,g
        print('level',r,len(T),data,flush=True)
        np.savez_compressed(S/f'r{r}_mesh.npz',points=x,cells=T,xstations=z['xstations'],volume=z['volume'],path=z['path'],components=z['components'])
        (S/f'r{r}_resolution.json').write_text(json.dumps(dict(cuts=cuts,wedges=data,tetra=len(T),min_volume=float(vol.min()),target=[nw,nh]),indent=1)+'\n')
if __name__=='__main__':make(Path(sys.argv[1]))
