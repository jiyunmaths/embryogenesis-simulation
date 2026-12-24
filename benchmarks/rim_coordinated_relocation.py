"""One fixed, bounded rim-neighbour relocation with volume-only correction."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path

import numpy as np

from benchmarks.rim_graded_subdivision import ROOT, audit, quality, sha
from embryo.vertex_doublet import signed_volume_gradient


def relocate(vertices, cells, interface):
    x = np.asarray(vertices, dtype=float)
    interface_ids = set(map(int, np.asarray(interface).ravel()))
    counts = Counter(tuple(sorted((int(f[k]), int(f[(k+1)%3]))))
                     for f in interface for k in range(3))
    rim = {v for e, count in counts.items() if count == 1 for v in e}
    neighbors = defaultdict(set)
    for faces in cells:
        for f in faces:
            for a,b in zip(f, np.roll(f, -1)):
                a,b = int(a),int(b)
                if a in rim and b not in interface_ids: neighbors[b].add(a)
                if b in rim and a not in interface_ids: neighbors[a].add(b)
    if not neighbors:
        raise ValueError('no free vertices connected to rim')
    movable = np.array([i for i in range(len(x)) if i not in interface_ids], dtype=int)
    targets = np.array([signed_volume_gradient(x,f)[0] for f in cells])
    y = x.copy()
    for v, connected in neighbors.items():
        y[v] += .1 * (np.mean(x[sorted(connected)], axis=0)-x[v])
    iteration = 0
    for iteration in range(21):
        vals = [signed_volume_gradient(y,f) for f in cells]
        errors = np.array([v[0] for v in vals])-targets
        if np.max(np.abs(errors)/np.abs(targets)) <= 1e-13:
            break
        if iteration == 20:
            raise FloatingPointError('volume correction did not converge')
        jac = np.stack([v[1][movable].ravel() for v in vals])
        step = -jac.T @ np.linalg.solve(jac @ jac.T, errors)
        y[movable] += step.reshape((-1,3))
    return y, dict(rim_neighbor_count=len(neighbors), correction_iterations=iteration)


def samples(vertices, faces):
    faces = np.asarray(faces)
    return np.vstack((vertices[np.unique(faces)], vertices[faces].mean(axis=1)))


def maximum_sample_distance(points, vertices, faces):
    """Exact Euclidean point-triangle distances for the stated sample points."""
    triangles = vertices[faces]
    a,b,c = triangles[:,0], triangles[:,1], triangles[:,2]
    ab,ac = b-a,c-a
    normal = np.cross(ab,ac)
    nn = np.einsum('ij,ij->i',normal,normal)
    if np.any(nn <= 0): raise ValueError('degenerate triangle')
    aa = np.einsum('ij,ij->i',ab,ab)
    abac = np.einsum('ij,ij->i',ab,ac)
    cc = np.einsum('ij,ij->i',ac,ac)
    denom = aa*cc-abac**2
    if np.any(denom <= 0): raise ValueError('degenerate triangle')
    overall = 0.
    for chunk in np.array_split(points, max(1, (len(points)+31)//32)):
        d = chunk[:,None,:]-a[None,:,:]
        signed = np.einsum('pfi,fi->pf',d,normal)
        plane = signed**2/nn
        u = np.einsum('pfi,fi->pf',d,ab)
        v = np.einsum('pfi,fi->pf',d,ac)
        s = (cc*u-abac*v)/denom
        t = (aa*v-abac*u)/denom
        inside = (s >= 0)&(t >= 0)&(s+t <= 1)
        best = np.where(inside,plane,np.inf)
        for start,end in ((a,b),(b,c),(c,a)):
            edge=end-start
            length=np.einsum('ij,ij->i',edge,edge)
            rel=chunk[:,None,:]-start[None,:,:]
            f=np.clip(np.einsum('pfi,fi->pf',rel,edge)/length,0,1)
            delta=rel-f[:,:,None]*edge[None,:,:]
            best=np.minimum(best,np.einsum('pfi,pfi->pf',delta,delta))
        overall=max(overall,float(np.sqrt(np.max(np.min(best,axis=1)))))
    return overall


def normal_displacement(x,y,cells):
    delta=y-x; largest=0.
    for faces in cells:
        p=x[faces]; n=np.cross(p[:,1]-p[:,0],p[:,2]-p[:,0]); n/=np.linalg.norm(n,axis=1)[:,None]
        values=np.abs(np.einsum('fki,fi->fk',delta[faces],n))
        largest=max(largest,float(np.max(values)))
    return largest


def run(root, output):
    root, output = Path(root), Path(output)
    output.mkdir(parents=True, exist_ok=False)
    parent_path=root/'result.json'; parent=json.loads(parent_path.read_text())
    inputs=[parent_path,*(root/(n+'.npz') for n in ('high_dt010','high_dt020'))]
    sources=[Path(__file__).resolve(),Path('docs/rim_relocation_protocol.md').resolve(),
             Path('benchmarks/rim_graded_subdivision.py').resolve(),Path('embryo/vertex_doublet.py').resolve(),
             Path('embryo/curved_contact_mesh_audit.py').resolve(),Path('embryo/vertex_intersection.py').resolve()]
    before={str(p):sha(p) for p in inputs+sources}
    report={'scope':'static only; fixed bond; no physical time','pins_before':before,'cases':{}}
    for name in ('high_dt010','high_dt020'):
        path=root/(name+'.npz')
        if sha(path) != parent['cases'][name]['sha256']: raise ValueError('parent hash mismatch')
        with np.load(path,allow_pickle=False) as z:
            x=z['final_vertices'].copy(); cells=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()]
            interface=z['interface_faces'].copy()
        base=audit(x,cells,interface)
        y, meta=relocate(x,cells,interface)
        candidate=audit(y,cells,interface)
        vols=np.array(base['volumes']); newvols=np.array(candidate['volumes'])
        L=float(np.mean(vols)**(1/3))
        q0=float(min(np.min(quality(x,f)) for f in cells)); q1=float(min(np.min(quality(y,f)) for f in cells))
        e0=sum(base['free_areas'])+2.4*sum(base['interface_areas'].values())
        e1=sum(candidate['free_areas'])+2.4*sum(candidate['interface_areas'].values())
        distance=max(maximum_sample_distance(samples(x,f),y,f) for f in cells)
        distance=max(distance,*(maximum_sample_distance(samples(y,f),x,f) for f in cells))
        displacement=float(np.max(np.linalg.norm(y-x,axis=1)))
        normal=normal_displacement(x,y,cells)
        # Fixed non-axis-aligned proper rotation and translation.
        axis=np.array([1.,2.,3.]); axis/=np.linalg.norm(axis); angle=.73
        cross=np.array([[0.,-axis[2],axis[1]],[axis[2],0.,-axis[0]],[-axis[1],axis[0],0.]])
        rot=np.eye(3)*np.cos(angle)+(1-np.cos(angle))*np.outer(axis,axis)+np.sin(angle)*cross
        shift=np.array([.31,-.49,.77]); transformed=x@rot.T+shift
        transformed_y,_=relocate(transformed,cells,interface)
        rigid_error=float(np.max(np.linalg.norm(transformed_y-(y@rot.T+shift),axis=1)))
        gates={k:bool(v) for k,v in dict(base_embedded=base['passed'],candidate_embedded=candidate['passed'],
            min_quality=q1>=.055,quality_improvement=q1-q0>=.005,
            volume=np.max(np.abs((newvols-vols)/vols))<=1e-10,energy=abs(e1-e0)/abs(e0)<=1e-4,
            vertex_displacement=displacement<=.06*L,normal_displacement=normal<=.01*L,
            sampled_surface_distance=distance<=.005*L,rigid_motion=rigid_error<=1e-10*L,
            interface_fixed=np.array_equal(x[np.unique(interface)],y[np.unique(interface)])).items()}
        mesh=output/(name+'_candidate.npz')
        with mesh.open('xb') as f:
            np.savez_compressed(f, vertices=y,original_vertices=x,cell_faces_0=cells[0],cell_faces_1=cells[1],interface_faces=interface)
        report['cases'][name]=dict(meta=meta,L=L,base_quality=q0,candidate_quality=q1,
            volume_relative_errors=((newvols-vols)/vols).tolist(),energy_jump=e1-e0,relative_energy_jump=(e1-e0)/e0,
            vertex_displacement_scaled=displacement/L,normal_displacement_scaled=normal/L,
            sampled_surface_distance_scaled=distance/L,rigid_motion_error_scaled=rigid_error/L,
            base_audit=base,candidate_audit=candidate,gates=gates,passed=all(gates.values()),candidate_sha256=sha(mesh))
        print(name, json.dumps(gates), 'quality', q1, flush=True)
    report['pins_after']={p:sha(p) for p in before}
    report['pins_unchanged']=report['pins_after']==before
    report['all_passed']=report['pins_unchanged'] and all(c['passed'] for c in report['cases'].values())
    with (output/'result.json').open('x') as f:
        json.dump(report,f,indent=2,sort_keys=True,allow_nan=False); f.write('\n')


if __name__ == '__main__':
    p=argparse.ArgumentParser(); p.add_argument('--root',default=str(ROOT)); p.add_argument('--output',required=True)
    args=p.parse_args(); run(args.root,args.output)
