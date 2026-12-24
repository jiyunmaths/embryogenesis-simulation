"""Geometric audit and alternate evaluation of patch quadrature on the saved fields."""
import sys,json
from pathlib import Path
import numpy as np
from meshes import fractions,coords
from patches import surface,match
from study import geom,read,write
def audit(S,geometry_only=False):
    patch=read(S/'patches.json'); roof=[x for x in patch if '-roof-' in x['name']]
    for p in roof:
        f=next(q for q in patch if q['name']==p['name'].replace('roof','floor'))
        a,b=np.array(p['vertices']),np.array(f['vertices'])
        b[:,2]*=-1
        np.testing.assert_allclose(a[np.lexsort(a.T[::-1])],b[np.lexsort(b.T[::-1])],rtol=0,atol=3e-12)
    ref=geom(np.load(S/'r0_mesh.npz')); stats=[]
    for k in range(4):
        file=S/f'r{k}_mesh.npz'
        if not file.exists():break
        z=np.load(file);x,t=z['points'],z['cells']; g=geom(z)
        assert g['components']==ref['components']==1
        for key in ['volume','port','surface']:np.testing.assert_allclose(g[key],ref[key],rtol=1e-8,atol=0)
        f,own,tri,n,area=surface(x,t);tt=match(tri,n,patch);valid=tt>=0
        levels,core=fractions(x,t,roof)
        if k:
            nw,nh=read(S/f'r{k}_resolution.json')['target']
            for v in levels:assert v['width_max']<=1/nw+1e-7 and v['depth_max']<=1/nh+1e-7
        widths=[];facecount=[];areaerr=[]
        for j,p in enumerate(patch):
            m=tt==j; a,at,zz=coords(x,roof[0 if p['name'].startswith('left-') else 1])
            w=np.divide(a,at,out=np.full_like(a,np.nan),where=abs(at)>1e-9)[f[m]]
            widths.append(float(np.average(np.nanmax(w,1)-np.nanmin(w,1),weights=area[m])))
            facecount.append(int(m.sum()));areaerr.append(float(abs(area[m].sum()/p['area']-1)))
            assert areaerr[-1]<1e-8 and np.max(np.abs(np.average(tri[m].mean(1),axis=0,weights=area[m])-p['centroid']))<1e-10
        row=dict(level=k,geometry=g,volume_resolution=levels,faces_per_patch=facecount,area_weighted_width_span=widths,relative_area_error=areaerr)
        if not geometry_only:
            row.update(independent_stress(S,k,x,t,f,own,tri,n,area,tt))
        stats.append(row)
    write(S/('geometry_audit.json' if geometry_only else 'independent_audit.json'),stats)
def independent_stress(S,k,x,t,faces,own,tri,n,area,tag):
    vel=np.load(S/f'r{k}_fields.npz');u,p=vel['u'],vel['p'];rg=np.load(S/f'r{k}_reaction.npz');rows=read(S/f'r{k}_wall.json')
    ids=np.flatnonzero(tag>=0);local=t[own[ids]]
    mask=(local[:,:,None]==faces[ids,None,:]);isface=mask.any(2)
    opposite=np.argmax(~isface,axis=1)
    fids=np.argmax(mask,axis=1);I=np.arange(len(ids))
    normal=n[ids]; ar=area[ids]; v=tri[ids];opp=x[local[I,opposite]];h=np.einsum('ij,ij->i',v[:,0]-opp,normal)
    assert np.min(h)>0
    foot=opp+h[:,None]*normal
    # Affine extension of the normal velocity on the face to the perpendicular foot.
    B=v[:,1:]-v[:,:1];uv=np.einsum('ij,ijk->ik',foot-v[:,0],np.linalg.pinv(B));w=np.column_stack([1-uv.sum(1),uv])
    un=np.einsum('ijk,ik->ij',u[own[ids]],normal)
    dn=(np.einsum('ij,ij->i',w,un[I[:,None],fids])-un[I,opposite])/h
    stress=(p[own[ids]]-.02*dn)*ar
    byface={tuple(sorted(a)):q for a,q in zip(rg['face'].tolist(),rg['force'])}
    err=[];wr=[]
    for j,pp in enumerate(rows):
        m=tag[ids]==j
        err.append(float(abs(stress[m].sum()/pp['stress_pN']-1)))
        wr.append(float(abs(sum(byface[tuple(sorted(i))] for i in faces[ids[m]].tolist())/pp['reaction_pN']-1)))
    assert max(err+wr)<1e-7
    return dict(stress_quadrature_relative_discrepancy=err,weak_force_sum_relative_discrepancy=wr)
if __name__=='__main__':audit(Path(sys.argv[1]),'--geometry' in sys.argv)
