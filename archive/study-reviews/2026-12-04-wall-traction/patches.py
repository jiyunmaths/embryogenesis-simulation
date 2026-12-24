from pathlib import Path
import hashlib,json
from itertools import combinations
import numpy as np
F=np.array(list(combinations(range(4),3))); OPP=np.array([3,2,1,0]); E=np.array(list(combinations(range(4),2)))
SOURCE='e4e487c88dff02398d38cf30156bd4fa5ce1ae5dfda8c68393e207bd31a6a53b'
def surface(x,t):
    faces=t[:,F].reshape(-1,3);keys=np.sort(faces,axis=1)
    ix=np.lexsort(keys.T[::-1]);eq=(keys[ix[:-1]]==keys[ix[1:]]).all(1)
    assert not np.any(eq[1:]&eq[:-1]); b=ix[~(np.r_[False,eq]|np.r_[eq,False])]
    tri=x[faces[b]]; av=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])/2; area=np.linalg.norm(av,axis=1)
    assert np.all(area>0)
    n=av/area[:,None];opp=x[t[b//4,OPP[b%4]]]
    n[np.einsum('ij,ij->i',n,opp-tri[:,0])>0]*=-1
    return faces[b], b//4,tri,n,area
def radial(x,pts,end):
    d=(1-end*pts[...,0]);r0=(-end*x[np.isclose(x[:,0],end),1]).max();r1=(-end*x[np.isclose(x[:,0],end*17/18),1]).max()
    return -end*pts[...,1]/(r0+18*d*(r1-r0))
def register(S):
    file=S/'source_mesh.npz';assert hashlib.sha256(file.read_bytes()).hexdigest()==SOURCE
    z=np.load(file);x,t=z['points'],z['cells'];idx,owner,tri,n,area=surface(x,t)
    c=tri.mean(1);patch=[]
    for end in [-1,1]:
        frac=radial(x,c,end);d=1-end*c[:,0]
        for j in np.flatnonzero((d>1e-12)&(d<1/18-1e-12)&(frac>34/36)&(frac<1)):
            name='-'.join(['left' if end<0 else 'right','roof' if n[j,2]>0 else 'floor','outer' if frac[j]>35/36 else 'inner','edge' if (tri[j,:,0]==end).sum()==2 else 'vertex'])
            patch.append(dict(name=name,vertices=tri[j].tolist(),area=float(area[j]),normal=n[j].tolist(),centroid=c[j].tolist()))
    patch.sort(key=lambda v:v['name']);assert len(patch)==len(set(v['name'] for v in patch))==16
    (S/'patches.json').write_text(json.dumps(patch,indent=1)+'\n')
def match(tri,n,patch):
    c=tri.mean(1);labels=np.full(len(c),-1,int)
    for i,v in enumerate(patch):
        a=np.array(v['vertices']);norm=np.array(v['normal'])
        idx=np.flatnonzero(((c>=a.min(0)-1e-11)&(c<=a.max(0)+1e-11)).all(1)&(n@norm>1-1e-9))
        # Face lies wholly inside its parent in physical three-dimensional space.
        test=tri[idx]-a[0]; plane=np.abs(test@norm).max(1)<1e-10
        ab=a[1:]-a[:1];uv=test@np.linalg.pinv(ab)
        inside=(uv.min((1,2))>=-1e-8)&(uv.sum(2).max(1)<=1+1e-8)
        take=idx[plane&inside];assert len(take)>0 and (labels[take]==-1).all()
        labels[take]=i
    return labels
def post(S,name):
    z=np.load(S/(name+'_mesh.npz'));x,t=z['points'],z['cells']
    dat=np.load(S/(name+'_fields.npz'));u,p=dat['u'],dat['p'];pa=json.loads((S/'patches.json').read_text())
    face,own,tri,n,area=surface(x,t);tag=match(tri,n,pa)
    # In this array grad[i,j] is du_j/dx_i. Its normal-normal contraction is invariant under transpose.
    v=x[t[own]]; du=u[own];grad=np.linalg.solve(v[:,1:]-v[:,:1],du[:,1:]-du[:,:1])
    deriv=np.einsum('ij,ijk,ik->i',n,grad,n)
    rr=np.load(S/(name+'_reaction.npz'))
    # Join by the three original global vertex ids, without assuming DOLFINx face order.
    sf=lambda ids:np.lexsort(np.sort(ids,1).T[::-1]); a,b=sf(face),sf(rr['face'])
    assert np.array_equal(np.sort(face[a],1),np.sort(rr['face'][b],1))
    react=np.empty(len(a));react[a]=rr['force'][b];const=np.empty(len(a));const[a]=rr['unit_force'][b]
    out=[]
    for i,v in enumerate(pa):
        m=tag==i;A=area[m].sum();N=np.sum(area[m,None]*n[m],axis=0);cent=np.average(tri[m].mean(1),axis=0,weights=area[m])
        assert abs(A/v['area']-1)<1e-8 and max(abs(cent-v['centroid']))<1e-10 and max(abs(N/A-v['normal']))<1e-8
        assert abs(const[m].sum()/A-1)<1e-8
        pressure=p[own[m]]@area[m];visc=-.02*deriv[m]@area[m]; direct=pressure+visc
        out.append(dict(name=v['name'],area=A,faces=int(m.sum()),reaction_pN=react[m].sum(),stress_pN=direct,pressure_pN=pressure,viscous_pN=visc,unit_pressure_relative_error=abs(const[m].sum()/A-1)))
    (S/(name+'_wall.json')).write_text(json.dumps(out,indent=2)+'\n');return out
