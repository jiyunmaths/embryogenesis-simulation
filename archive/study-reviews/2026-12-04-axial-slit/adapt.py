"""Pressure-directed axial bisection of a fixed tetrahedral wet domain."""
from pathlib import Path
from itertools import combinations
import json,sys
import numpy as np
from sections import integrate,port
F=np.array(list(combinations(range(4),3))); E=np.array(list(combinations(range(4),2)))
def face_data(x,t,p,u,lo,hi):
    faces=t[:,F].reshape(-1,3); keys=np.sort(faces,axis=1)
    order=np.lexsort(keys.T[::-1]); same=np.all(keys[order][1:]==keys[order][:-1],axis=1)
    assert not np.any(same[:-1]&same[1:])
    ii=order[:-1][same]; jj=order[1:][same]
    boundary=order[~(np.r_[False,same]|np.r_[same,False])]
    xyz=x[faces]; normal=np.cross(xyz[:,1]-xyz[:,0],xyz[:,2]-xyz[:,0])*.5
    flow=np.einsum('ij,ij->i',normal,u[:,F].mean(axis=2).reshape(-1,3))
    # Local vertex ordering may differ across a shared face. Compare magnitudes.
    continuity=float(np.max(abs(abs(flow[ii])-abs(flow[jj]))))
    weight=np.abs(p[ii//4]-p[jj//4])*.5*(abs(flow[ii])+abs(flow[jj]))
    acc=np.bincount(ii//4,weight*.5,minlength=len(t))+np.bincount(jj//4,weight*.5,minlength=len(t))
    for xx,head in [(lo,.5),(hi,-.5)]:
        idx=boundary[np.all(xyz[boundary,:,0]==xx,axis=1)]
        np.add.at(acc,idx//4,abs(p[idx//4]-head)*abs(flow[idx]))
    return acc,continuity
def split(x,t,edges):
    nodes=x.tolist(); cells=dict(enumerate(map(tuple,t.tolist())))
    stars=[set() for _ in nodes]
    for k,tet in cells.items():
        for a in tet: stars[a].add(k)
    nextid=len(cells)
    for a,b in edges:
        inc=sorted(stars[a]&stars[b])
        assert inc
        m=len(nodes); nodes.append(((x[a]+x[b])*.5).tolist()); stars.append(set())
        for k in inc:
            old=cells.pop(k)
            for v in old:stars[v].remove(k)
            for vert in (a,b):
                child=tuple(m if v==vert else v for v in old); cells[nextid]=child
                for v in child:stars[v].add(nextid)
                nextid+=1
    return np.array(nodes),np.array(list(cells.values()),dtype=t.dtype)
def analyze(S,k,theta=.65,write_next=True,cap=130000):
    name=f'level{k}'; z=np.load(S/(name+'_mesh.npz')); dat=np.load(S/(name+'_fields.npz'))
    x,t=z['points'],z['cells']; p,u=dat['p'],dat['u']; pt=x[t]; xs=pt[:,:,0]; center=xs.mean(1)
    lo,hi=z['xstations'][[0,-1]]; middle=.5*(lo+hi); acc,jump=face_data(x,t,p,u,lo,hi)
    assert np.isfinite(acc).all() and np.all(acc>=0)
    halves=[]; chosen=[]
    for side,mask in enumerate([center<middle,center>=middle]):
        ids=np.flatnonzero(mask); order=ids[np.argsort(-acc[ids],kind='stable')]; cumulative=acc[order].cumsum()
        assert cumulative[-1]>0
        select=order[:np.searchsorted(cumulative,theta*cumulative[-1])+1];chosen.extend(select)
        d=abs(center[ids]-(lo if side==0 else hi))
        j=np.argsort(d); cd=acc[ids[j]].cumsum()/acc[ids].sum()
        halves.append(dict(marked=len(select),fraction=float(acc[select].sum()/cumulative[-1]),
            distance_um_at_50_90_percent=[float(d[j[np.searchsorted(cd,a)]]) for a in [.5,.9]],
            indicator_sum=float(cumulative[-1])))
    idx=np.asarray(chosen); vertices=t[idx]; s=xs[idx]; mid=(s.min(1)+s.max(1))*.5
    a,b=s[:,E[:,0]],s[:,E[:,1]]
    crossing=(np.minimum(a,b)<mid[:,None])&(np.maximum(a,b)>mid[:,None])
    assert np.all(crossing.any(1))
    edges=np.unique(np.sort(vertices[:,E][crossing],axis=1),axis=0)
    # Constant cell pressure, integrated independently on triangulated slice polygons.
    fake=np.zeros_like(u);fake[:,:,0]=p[:,None]; profiles=[]
    offsets=1.13*2.**(-np.arange(1,22))
    for pos in np.r_[lo,lo+offsets[::-1],middle+.00000073,hi-offsets,hi]:
        val,area=(port if pos==lo or pos==hi else integrate)(pt,fake,pos)
        profiles.append([float(pos),float(val/area),float(area)])
    diag=dict(level=k,theta=theta,halves=halves,edges=len(edges),face_flow_jump=jump,profile_x_pressure_area=profiles)
    if write_next:
        y,v=split(x,t,edges); cv=np.abs(np.linalg.det(y[v[:,1:]]-y[v[:,:1]]))/6
        assert cv.min()>0 and abs(cv.sum()/float(z['volume'])-1)<1e-10
        diag.update(next_tetra=len(v),next_min_volume=float(cv.min()))
        if len(v)<=cap:
            np.savez_compressed(S/(f'level{k+1}_mesh.npz'),points=y,cells=v,xstations=z['xstations'],volume=z['volume'],path=z['path'],components=z['components'])
    (S/(name+'_adapt.json')).write_text(json.dumps(diag,indent=1)+'\n');return diag
if __name__=='__main__': analyze(Path(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]))
