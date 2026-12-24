"""Audit archived levels without using the solver's mesh ordering or gate flags."""
from pathlib import Path
import json,sys,hashlib
from itertools import combinations
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from sections import integrate,port
from adapt import F,split,face_data
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
ORIGIN='a2b6d284b34ac029a20f394d9621a58976f07b460635acf8d2507bd2c9f8f591'
def stats(x,t):
    v=x[t]; vol=np.linalg.det(v[:,1:]-v[:,:1])/6
    assert vol.min()>0
    faces=np.sort(t[:,F].reshape(-1,3),axis=1); idx=np.lexsort(faces.T[::-1])
    eq=np.all(faces[idx][1:]==faces[idx][:-1],axis=1); assert not (eq[1:]&eq[:-1]).any()
    i,j=idx[:-1][eq]//4,idx[1:][eq]//4
    adj=coo_matrix((np.ones(len(i),bool),(i,j)),(len(t),len(t)))
    nc=int(connected_components(adj,directed=False,return_labels=False))
    boundary=idx[~(np.r_[False,eq]|np.r_[eq,False])]; s=x[faces[boundary]]
    area=np.linalg.norm(np.cross(s[:,1]-s[:,0],s[:,2]-s[:,0]),axis=1)/2
    return dict(nc=nc,boundary_area=float(area.sum()),min_volume=float(vol.min()),volume=float(vol.sum()))
def basic():
    # A linear axial field integrates exactly over each triangular interior cut.
    shape=np.array([[[0.,0,0],[0,1,0],[0,0,1],[1,0,0]]])
    field=np.zeros_like(shape);field[:,:,0]=3+7*shape[:,:,0]
    for pos in [.03,.4,.67]:
        integral,area=integrate(shape,field,pos)
        np.testing.assert_allclose(area,.5*(1-pos)**2,rtol=1e-12)
        np.testing.assert_allclose(integral/area,3+7*pos,rtol=1e-12)
    x=np.array([[0.,0,0],[1,0,0],[0,1,0],[0,0,1],[0,0,-1]])
    t=np.array([[0,1,2,3],[0,2,1,4]])
    orig=stats(x,t); y,h=split(x,t,[(0,1),(1,2),(1,3)])
    next_=stats(y,h)
    assert orig['nc']==next_['nc']==1 and len(h)==7
    for field in ['volume','boundary_area']:np.testing.assert_allclose(orig[field],next_[field],rtol=1e-13)
    # Jump of 2 pressure units across a face of area .5 carrying speed 3.
    u=np.zeros((2,4,3));u[:,:,2]=3.;w,j=face_data(x,t,np.array([1.,-1.]),u,-10,10)
    np.testing.assert_allclose(w,[1.5,1.5]);assert j==0
def audit(S):
    basic();assert sha(S/'level0_mesh.npz')==ORIGIN
    ladder=json.loads((S/'ladder.json').read_text()); result=[];previous=None; streak=0;pairs=[]
    for entry in ladder['levels']:
        k=entry['level'];name=f'level{k}'
        z=np.load(S/(name+'_mesh.npz')); x,t=z['points'],z['cells']; v=x[t]
        d=np.load(S/(name+'_fields.npz')); u,p=d['u'],d['p']
        assert np.isfinite(p).all() and np.isfinite(u).all()
        geo=stats(x,t); original=geo if k==0 else original
        assert geo['nc']==1
        for fld in ['volume','boundary_area']:assert abs(geo[fld]/original[fld]-1)<1e-8
        ends=np.array([port(v,u,q) for q in [-1.,1.]])
        Q=float(np.mean(ends[:,0])); flow=json.loads((S/(name+'_flow.json')).read_text())['results'][0]
        np.testing.assert_allclose(Q,flow['Q'],rtol=2e-8,atol=0)
        rates=np.array([integrate(v,u,q)[0] for q in flow['cut_x']])
        qa=float(np.max(abs(np.r_[ends[:,0],rates]-Q))/abs(Q))
        ratio=float(flow['viscous_work']/Q)
        if k==0:area0=ends[:,1]
        geometry=abs(ends[:,1]/area0-1).max()<1e-8
        good=bool(qa<.01 and abs(ratio-1)<.01 and geometry and Q>0)
        delta=float(Q/previous-1) if k else None
        close=good and k>0 and abs(delta)<.05
        streak=streak+1 if close else 0
        if streak>=2:pairs.append([k-2,k-1,k])
        disp=json.loads((S/(name+'_adapt.json')).read_text())
        prof=np.array(disp['profile_x_pressure_area'])
        left=np.argmin(abs(prof[:,0]-(-1+.001103515625)));right=np.argmin(abs(prof[:,0]-(1-.001103515625)))
        # Port pressures are normal tractions. Only quote pressure across interior cuts as a fluid pressure.
        result.append(dict(level=k,tetra=len(t),dofs=entry['dofs'],Q=Q,relative_change=delta,
                   section_relative=qa,port_area=ends[:,1].tolist(),power_ratio=ratio,checks_passed=good,
                   pressure_sample=dict(x=prof[[left,right],0].tolist(),p=prof[[left,right],1].tolist(),
                       interior_drop_Pa=float(prof[left,1]-prof[right,1]),port_traces_Pa=prof[[0,-1],1].tolist()),
                   indicator_d50_d90_um=[i['distance_um_at_50_90_percent'] for i in disp['halves']],
                   surface=geo,peak_MB=entry['peak_MB'],broader_marking=entry['broad_check']))
        previous=Q
    out=dict(source_sha256=ORIGIN,termination=ladder['status'],successive_pairs=pairs,levels=result)
    (S/'verification.json').write_text(json.dumps(out,indent=2)+'\n')
    return out
if __name__=='__main__': audit(Path(sys.argv[1]))
