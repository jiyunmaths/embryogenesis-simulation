"""Reconstruct connectivity and surface flux errors from the saved numerical products."""
from pathlib import Path
from itertools import combinations
import json,sys,hashlib
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from setup_case import put,SOURCE
def topo(x,t):
    tet=x[t];v=abs(np.linalg.det(tet[:,1:]-tet[:,:1]))/6;assert v.min()>0
    faces=np.array(list(combinations(range(4),3)));f=np.sort(t[:,faces].reshape(-1,3),axis=1)
    order=np.lexsort(f.T[::-1]);same=np.all(f[order[:-1]]==f[order[1:]],axis=1)
    assert not np.any(same[:-1]&same[1:])
    pair=np.column_stack((order[:-1][same]//4,order[1:][same]//4))
    nc,c=connected_components(coo_matrix((np.ones(len(pair),bool),pair.T),shape=(len(t),len(t))),directed=False)
    idx=order[~(np.r_[same,False]|np.r_[False,same])];p=x[f[idx]];components=[];areas=[]
    for pos in [x[:,0].min(),x[:,0].max()]:
        sel=np.all(p[:,:,0]==pos,axis=1);tri=p[sel];areas.append(float(np.linalg.norm(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]),axis=1).sum()/2));components.append(np.unique(c[idx[sel]//4]))
    return dict(volume=v.sum(),path=bool(len(np.intersect1d(*components))),components=nc,area=areas)
def full(S):
    results={};q=lambda j,l:j[l]['forward']['Q']
    for f in sorted(S.glob('*_flow.json')):
        js=json.loads(f.read_text());name=js['case'];z=np.load(S/(name+'_mesh.npz'));actual=topo(z['points'],z['cells'])
        d=js['results'][0];assert actual['path']==d['path'] and actual['components']==d['nc']
        np.testing.assert_allclose(actual['volume'],z['volume'],rtol=5e-13)
        np.testing.assert_allclose(actual['area'],d['area'],rtol=2e-12,atol=1e-18)
        assert len(d['flux'])==3*(len(z['xstations'])-1)
        Q=np.mean(d['ports']);absolute=np.max(abs(np.array(d['flux'])-Q));assert absolute==d['max_abs_error']
        results[name]=dict(geometry=actual,tetra=js['tetra'],dofs=js['dofs'],forward={k:d[k] for k in ['Q','area','ports','max_abs_error','max_relative_error','gate','div_L1','viscous_work','port_work','power_error','worst_cut']},samples=len(d['flux']))
        if d['path']: assert d['viscous_work']>0 and Q>0
        if name=='open':
            assert np.max(abs(np.array(js['results'][0]['flux'])+js['results'][1]['flux']))<1e-12 and max(abs(np.array(js['results'][2]['flux'])))==0
        if name=='plug':assert not actual['path'] and max(abs(np.array(d['flux'])))<1e-12
    controls={}
    for k in ['open','openfine','small','wedge_coarse','wedge_fine']:
        R=.85;b=.044 if k=='small' else .22
        exact=np.pi*R**3*b**3/(4*.02*2*(R**2+b**2)) if not k.startswith('wedge') else .1*16*.65/9
        controls[k]=dict(exact=exact,relative_error=abs(q(results,k)/exact-1))
    assert controls['openfine']['relative_error']<controls['open']['relative_error'] and controls['wedge_fine']['relative_error']<controls['wedge_coarse']['relative_error']
    assert all(controls[k]['relative_error']<.10 for k in ('openfine','small','wedge_fine'))
    fixed=['end3']+[f'end3_{i}' for i in range(1,5) if f'end3_{i}' in results]
    frozen_increment=[]
    for a,b in zip(fixed,fixed[1:]):
        np.testing.assert_allclose(results[a]['geometry']['area'],results[b]['geometry']['area'],rtol=2e-12)
        np.testing.assert_allclose(results[a]['geometry']['volume'],results[b]['geometry']['volume'],rtol=2e-12)
        frozen_increment.append(abs(q(results,b)-q(results,a))/q(results,a))
    geom={}
    for k in ('base','end2','end3','front2','front3'):
        z=np.load((S if k.startswith('front') else SOURCE)/(k+'.npz'));trace=z['trace'];r=trace[-1];assert r[0]==16
        geom[k]=dict(grid=[len(z['x'])-1,len(z['s'])-1,int(z['k'])],time=r[0],end_sites=r[22:24],end_heights=r[24:26],end_area=r[26:28],chamber_error=max(abs(trace[:,6:8]).ravel()),min_outer_clearance=min(trace[:,21]),midcut_fraction=max(trace[:,9]/np.maximum(.1,trace[:,3])),first_contact=float(trace[trace[:,19]>0,0][0]),path=bool(r[18]),G=q(results,k))
        assert geom[k]['path']==results[k]['geometry']['path'];np.testing.assert_allclose(r[26:28],results[k]['geometry']['area'],rtol=1e-12)
    change=lambda a,b:abs(np.array(b)-a)/np.maximum(abs(np.array(a)),1e-300)
    changes={f'{a}_to_{b}':dict(area=change(geom[a]['end_area'],geom[b]['end_area']),flow=float(change(geom[a]['G'],geom[b]['G']))) for a,b in [('end3','front2'),('front2','front3')]}
    put(S/'verification.json',dict(solver=results,controls=controls,fixed_increment_vs_previous=frozen_increment,mechanical_geometry=geom,mechanical_change_vs_previous=changes))
if __name__=='__main__':full(Path(sys.argv[1]))
