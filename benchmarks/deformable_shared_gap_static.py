"""Registered static prerequisite for the shared-shape gap pilot."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.linalg import cholesky
from benchmarks.deformable_loaded_contact import ROOT, SOURCE, AUDIT, sha, write_json
from benchmarks.rim_moving_balanced_cap import clean
from embryo.deformable_loaded_contact import load_shape
from embryo.deformable_gap_contact import SharedShapeGap
from embryo.rim_consistent_metric import ConsistentMetricDoublet
from embryo.vertex_doublet import signed_volume_gradient


def drag_direct(x, cells, edges, v, gap_v):
    out=0.
    for k,faces in enumerate(cells):
        vel=v+np.array([0,0,(.5 if k==0 else -.5)*gap_v])
        p=x[faces];area=np.linalg.norm(np.cross(p[:,1]-p[:,0],p[:,2]-p[:,0]),axis=1)/2
        a=vel[faces];out+=np.sum(area*(np.sum(a*a,axis=(1,2))+np.sum(a.sum(axis=1)**2,axis=1))/12)
        length=np.linalg.norm(x[edges[:,1]]-x[edges[:,0]],axis=1);u=vel[edges]
        out+=.2*np.sum(length*(np.sum(u*u,axis=(1,2))+np.sum(u.sum(axis=1)**2,axis=1))/6)
    return float(out)


def run(output):
    out=Path(output);out.mkdir(parents=True,exist_ok=False)
    source=json.loads((SOURCE/'result.json').read_text());audited=json.loads(AUDIT.read_text())
    if not source['passed'] or not audited['independently_passed'] or audited['producer_sha256']!=sha(SOURCE/'result.json'):
        raise ValueError('source not independently qualified')
    paths=[Path(__file__).resolve(),ROOT/'docs/deformable_shared_gap_protocol.md',ROOT/'embryo/deformable_gap_contact.py',
      ROOT/'embryo/deformable_loaded_contact.py',ROOT/'embryo/rim_consistent_metric.py',ROOT/'embryo/rim_line_friction.py',
      ROOT/'embryo/vertex_mechanics_budgeted.py',ROOT/'embryo/vertex_mechanics_fast.py',ROOT/'embryo/vertex_doublet.py',
      ROOT/'benchmarks/rim_moving_balanced_cap.py',ROOT/'docs/deformable_shared_gap_static_serialization_rerun.md',
      ROOT/'archive/study-launches/2026-11-16-deformable-shared-gap/static-v1.py',SOURCE/'result.json',AUDIT]
    for n in (16,32):paths.append(SOURCE/f'control_n{n}_dt16384.npz')
    pins={str(p):sha(p) for p in paths};cases={}
    for n in (16,32):
        name=f'control_n{n}_dt16384';p=SOURCE/(name+'.npz')
        if sha(p)!=source['cases'][name]['states_sha']:raise ValueError('source hash mismatch')
        with np.load(p) as z:
            x=z['states'][0].copy();cells=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()]
            patch=z['interface_faces'].copy();targets=z['target_volumes'].copy()
        base=ConsistentMetricDoublet(x,cells,patch,friction_length=.2,gamma_medium=1.,gamma_contact=1.2,
          mobility=.05,target_volumes=targets,minimum_triangle_quality=.15,minimum_area_scaled=1e-10,minimum_edge_scaled=1e-8)
        b=load_shape(cells,len(x));model=SharedShapeGap(base,b);rng=np.random.default_rng(83)
        direction=rng.normal(size=3*len(x)+1);dx=direction[:-1].reshape(x.shape);dg=direction[-1];h=1e-6;gap=.03
        energy,gradient=model.energy_gradient(x,gap)
        fd=(model.energy_gradient(x+h*dx,gap+h*dg)[0]-model.energy_gradient(x-h*dx,gap-h*dg)[0])/(2*h)
        exact=float(gradient@direction);fd_error=abs(fd-exact)
        q=lambda xx,gg:float(np.sum(b*xx)+gg)
        load_fd=(q(x+h*dx,gap+h*dg)-q(x-h*dx,gap-h*dg))/(2*h)
        load_exact=float(np.r_[b.ravel(),1.]@direction)
        matrix=model.metric(x);factor=cholesky(matrix.toarray(),lower=True,check_finite=True)
        drag=float(direction@(matrix@direction));direct=drag_direct(x,cells,model.rim_edges,dx,dg)
        bonded=model.solve(x,0,0,True); opened=model.solve(x,gap,0,False)
        xx,opened_faces=model.open_geometry(x,0.)
        mapped=np.array([signed_volume_gradient(xx,f)[0] for f in opened_faces])
        shell_areas=[]
        for faces in opened_faces:
            triangles=xx[faces]
            shell_areas.append(float(np.linalg.norm(np.cross(triangles[:,1]-triangles[:,0],triangles[:,2]-triangles[:,0]),axis=1).sum()/2))
        p=x[patch];patch_area=float(np.linalg.norm(np.cross(p[:,1]-p[:,0],p[:,2]-p[:,0]),axis=1).sum()/2)
        energy_zero=sum(shell_areas)-.8*patch_area
        coupling=float(np.max(abs(matrix[:-1,-1].toarray())))
        gates={'energy_gradient':fd_error<=1e-5*max(1,abs(exact)),
          'load_gradient':abs(load_fd-load_exact)<=1e-5*max(1,abs(load_exact)),
          'spd':bool(np.min(np.diag(factor))>0),'drag':abs(drag-direct)<=1e-12*max(1,abs(direct)),
          'coupling':coupling>1e-12,'closed_kkt':bonded['kkt']<=1e-10 and bonded['constraint']<=1e-10,
          'open_kkt':opened['kkt']<=1e-10 and opened['constraint']<=1e-10,'reaction':bonded['reaction']>=0,
          'map_volume':float(np.max(abs(mapped-bonded['volumes'])))<=1e-10,
          'map_energy':abs(energy_zero-bonded['energy'])<=1e-10,
          'map_position':all(np.allclose(xx[np.unique(f)],x[np.unique(c)],atol=0,rtol=0) for f,c in zip(opened_faces,cells))}
        npz=out/f'static_n{n}.npz'
        np.savez_compressed(npz,vertices=x,cell_faces_0=cells[0],cell_faces_1=cells[1],interface_faces=patch,
          targets=targets,load_gradient=b,direction=direction,energy_gradient=gradient,energy=energy,gap=gap,
          matrix_data=matrix.data,matrix_indices=matrix.indices,matrix_indptr=matrix.indptr,matrix_shape=matrix.shape,
          velocity_closed=bonded['velocity'],velocity_open=opened['velocity'],multipliers_closed=bonded['multipliers'],
          multipliers_open=opened['multipliers'],shell_vertices=xx,shell_faces_0=opened_faces[0],shell_faces_1=opened_faces[1])
        cases[str(n)]={'gates':gates,'sha256':sha(npz),'fd_error':fd_error,'load_fd_error':abs(load_fd-load_exact),
          'drag_error':abs(drag-direct),'coupling_max':coupling,'reaction':bonded['reaction']}
        print(n,json.dumps(clean(gates),allow_nan=False),flush=True)
    after={p:sha(p) for p in pins};result={'pins_before':pins,'pins_after':after,'cases':cases}
    result['passed']=bool(after==pins and len(cases)==2 and all(all(c['gates'].values()) for c in cases.values()))
    write_json(out/'result.json',clean(result))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);run(p.parse_args().output)
