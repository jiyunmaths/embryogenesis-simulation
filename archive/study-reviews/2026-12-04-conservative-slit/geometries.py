from setup_case import *
from itertools import combinations
def cad(L,h,r):
    W=Wet(L,h)
    return L.coords(h,r)[W.old],W.t.copy(),bool(W.path),W.nc
def volume(x,t):
    v=x[t];return np.abs(np.linalg.det(v[:,1:]-v[:,:1])).sum()/6
def refine(x,t):
    # Bisect every edge of tetrahedra with a wet triangular face in an end plane.
    # Split every incident tet, including those outside the marked tetrahedron.
    lo,hi=x[:,0].min(),x[:,0].max();v=x[t,0]
    near=t[((v==lo).sum(1)>=3)|((v==hi).sum(1)>=3)]
    e=np.unique(np.sort(near[:,np.array(list(combinations(range(4),2)))].reshape(-1,2),axis=1),axis=0)
    order=np.argsort(-np.linalg.norm(x[e[:,1]]-x[e[:,0]],axis=1),kind='stable')
    for a,b in e[order]:
        match=(t==a).any(1)&(t==b).any(1)
        if not match.any():continue
        mid=len(x);x=np.vstack([x,(x[a]+x[b])/2]);ta=t[match].copy();tb=ta.copy();ta[ta==a]=mid;tb[tb==b]=mid;t=np.vstack([t[~match],ta,tb])
    return x,t
def case(S,name):
    if name in ['open','openfine','small','taper','plug','bypass']:
        n,m,k=(8,24,8) if name in ['openfine','small'] else (6,16,5)
        s=np.sin(np.linspace(-np.pi/2,np.pi/2,m+1));x=np.linspace(-1,1,n+1)
        L=Grid(x,s,k);r=np.full((n+1,2),.85);h=np.tile((.088 if name=='small' else .44)*np.sqrt(np.maximum(0,1-s*s)),(n+1,1))
        if name=='taper':h*=1-.65*(1-abs(x[:,None]))
        if name in ['plug','bypass']:
            h[n//2]=0
            if name=='bypass':h[n//2,4:9]=.09
        xx,t,path,nc=cad(L,h,r)
    else:
        parts=name.split('_');lab=parts[0]
        z=np.load((S if lab.startswith('front') else SOURCE)/(lab+'.npz'));ix=np.where(z['shape_time']==16)[0];assert len(ix)==1
        L=Grid(z['x'],z['s'],int(z['k']));x=L.xx;h=z['h'][ix[0]];r=z['r'][ix[0]];xx,t,path,nc=cad(L,h,r)
    v0=volume(xx,t)
    for _ in range(int(name.split('_')[1]) if '_' in name else 0):xx,t=refine(xx,t)
    assert abs(volume(xx,t)-v0)<1e-12*max(1,v0)
    v=xx[t]
    # Orient tetrahedra positively before handing to external solver.
    neg=np.linalg.det(v[:,1:]-v[:,:1])<0;t[neg]=t[neg][:,[1,0,2,3]]
    np.savez_compressed(S/(name+'_mesh.npz'),points=xx,cells=t,xstations=x,volume=v0,path=path,components=nc)
if __name__=='__main__':
    S=Path(sys.argv[1])
    for lab in sys.argv[2:]:case(S,lab)
