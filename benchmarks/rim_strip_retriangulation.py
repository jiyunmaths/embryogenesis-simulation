"""Static coordinated retriangulation of a bonded doublet's two rim bands."""
from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np

from benchmarks.rim_graded_subdivision import ROOT, audit, quality, sha
from benchmarks.rim_coordinated_relocation import maximum_sample_distance, normal_displacement, samples
from embryo.vertex_doublet import signed_volume_gradient


def strip_retriangulate(x, cells, interface):
    x=np.asarray(x,dtype=float)
    counts=Counter(tuple(sorted((int(f[k]),int(f[(k+1)%3])))) for f in interface for k in range(3))
    rim={v for e,n in counts.items() if n == 1 for v in e}
    if len(rim) < 3: raise ValueError('invalid interface rim')
    out_points=[p.copy() for p in x]
    out_cells=[]
    for cell in cells:
        two=[(idx,list(map(int,f))) for idx,f in enumerate(cell) if len(set(f)&rim)==2]
        # All and only rim-boundary interface faces also touch two rim vertices.
        interface_keys={tuple(sorted(map(int,f))) for f in interface}
        two=[(idx,f) for idx,f in two if tuple(sorted(f)) not in interface_keys]
        if len(two)!=len(rim): raise ValueError('expected one two-rim free face per rim edge')
        mapping={}; records=[]; remove=set()
        for idx,f in two:
            for _ in range(3):
                if f[0] not in rim: break
                f=f[1:]+f[:1]
            outer,a,b=f
            if a in mapping: raise ValueError('duplicate rim sector')
            mapping[a]=outer
            records.append((idx,outer,a,b))
        if set(mapping)!=rim: raise ValueError('rim sectors incomplete')
        sector_faces=[]
        for idx,outer,a,b in records:
            nextouter=mapping[b]
            expected=(outer,b,nextouter)
            matches=[]
            for j,f in enumerate(cell):
                f=list(map(int,f))
                if any(tuple(f[k:]+f[:k])==expected for k in range(3)):
                    matches.append(j)
            if len(matches)!=1 or matches[0] in remove:
                raise ValueError('nonconforming or ambiguously oriented annular strip')
            remove.update((idx,matches[0])); sector_faces.append((outer,a,b,nextouter))
        if len(remove)!=2*len(rim): raise ValueError('overlapping strip faces')
        rings={}
        for a,outer in sorted(mapping.items()):
            ring=[a]
            for t in (.2,.4,.6,.8):
                ring.append(len(out_points)); out_points.append((1-t)*x[a]+t*x[outer])
            ring.append(outer); rings[a]=ring
        new=[list(map(int,f)) for j,f in enumerate(cell) if j not in remove]
        for outer,a,b,nextouter in sector_faces:
            if mapping[b]!=nextouter: raise ValueError('sector pairing mismatch')
            for layer in range(5):
                lo_a,lo_b=rings[a][layer],rings[b][layer]
                hi_a,hi_b=rings[a][layer+1],rings[b][layer+1]
                new.extend(([hi_a,lo_a,lo_b],[hi_a,lo_b,hi_b]))
        out_cells.append(np.asarray(new,dtype=int))
    return np.asarray(out_points),out_cells


def correct_volumes(x,cells,interface,target):
    y=x.copy(); blocked=set(map(int,interface.ravel()))
    movable=np.array([i for i in range(len(y)) if i not in blocked],dtype=int)
    for iteration in range(21):
        vals=[signed_volume_gradient(y,f) for f in cells]
        error=np.array([v[0] for v in vals])-target
        if np.max(np.abs(error)/np.abs(target))<=1e-13: return y,iteration
        if iteration==20: raise FloatingPointError('volume correction failed')
        jac=np.stack([v[1][movable].ravel() for v in vals])
        y[movable]+=(-jac.T@np.linalg.solve(jac@jac.T,error)).reshape(-1,3)


def candidate(x,cells,interface):
    target=np.array([signed_volume_gradient(x,f)[0] for f in cells])
    y,newcells=strip_retriangulate(x,cells,interface)
    z,n=correct_volumes(y,newcells,interface,target)
    return z,newcells,n


def run(root,output):
    root,output=Path(root),Path(output); output.mkdir(parents=True,exist_ok=False)
    parent_path=root/'result.json'; parent=json.loads(parent_path.read_text())
    inputs=[parent_path,*(root/(n+'.npz') for n in ('high_dt010','high_dt020'))]
    sources=[Path(__file__).resolve(),Path('docs/rim_strip_retriangulation_protocol.md').resolve(),
             Path('benchmarks/rim_coordinated_relocation.py').resolve(),Path('benchmarks/rim_graded_subdivision.py').resolve(),
             Path('embryo/vertex_doublet.py').resolve(),Path('embryo/curved_contact_mesh_audit.py').resolve(),
             Path('embryo/vertex_intersection.py').resolve()]
    before={str(p):sha(p) for p in inputs+sources}; report={'pins_before':before,'cases':{},
        'scope':'static fixed-bond strip replacement; no physical time'}
    for name in ('high_dt010','high_dt020'):
        path=root/(name+'.npz')
        if sha(path)!=parent['cases'][name]['sha256']: raise ValueError('parent hash mismatch')
        with np.load(path,allow_pickle=False) as z:
            x=z['final_vertices'].copy(); cells=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()]; interface=z['interface_faces'].copy()
        base=audit(x,cells,interface)
        y,newcells,it=candidate(x,cells,interface)
        checked=audit(y,newcells,interface)
        vols=np.array(base['volumes']); newvols=np.array(checked['volumes']); L=float(np.mean(vols)**(1/3))
        q0=float(min(np.min(quality(x,f)) for f in cells)); q1=float(min(np.min(quality(y,f)) for f in newcells))
        e0=sum(base['free_areas'])+2.4*sum(base['interface_areas'].values())
        e1=sum(checked['free_areas'])+2.4*sum(checked['interface_areas'].values())
        distance=max(maximum_sample_distance(samples(x,f),y,g) for f,g in zip(cells,newcells))
        distance=max(distance,*(maximum_sample_distance(samples(y,g),x,f) for f,g in zip(cells,newcells)))
        displacement=float(np.max(np.linalg.norm(y[:len(x)]-x,axis=1)))
        normal=normal_displacement(x,y[:len(x)],cells)
        axis=np.array([1.,2.,3.]); axis/=np.linalg.norm(axis); angle=.73
        cross=np.array([[0.,-axis[2],axis[1]],[axis[2],0.,-axis[0]],[-axis[1],axis[0],0.]])
        rot=np.eye(3)*np.cos(angle)+(1-np.cos(angle))*np.outer(axis,axis)+np.sin(angle)*cross
        shift=np.array([.31,-.49,.77]); transformed,new2,_=candidate(x@rot.T+shift,cells,interface)
        if any(not np.array_equal(a,b) for a,b in zip(newcells,new2)): raise ValueError('rigid transform changed topology')
        rigid_error=float(np.max(np.linalg.norm(transformed-(y@rot.T+shift),axis=1)))
        gates={k:bool(v) for k,v in dict(base_embedded=base['passed'],candidate_embedded=checked['passed'],
            min_quality=q1>=.055,quality_improvement=q1-q0>=.005,volume=np.max(np.abs((newvols-vols)/vols))<=1e-10,
            energy=abs(e1-e0)/abs(e0)<=1e-4,vertex_displacement=displacement<=.06*L,
            normal_displacement=normal<=.01*L,sampled_surface_distance=distance<=.005*L,rigid_motion=rigid_error<=1e-10*L,
            interface_fixed=np.array_equal(x[np.unique(interface)],y[np.unique(interface)])).items()}
        mesh=output/(name+'_candidate.npz')
        with mesh.open('xb') as f:
            np.savez_compressed(f,vertices=y,original_vertices=x,cell_faces_0=newcells[0],cell_faces_1=newcells[1],interface_faces=interface)
        report['cases'][name]=dict(L=L,base_quality=q0,candidate_quality=q1,inserted_vertices=len(y)-len(x),
            correction_iterations=it,volume_relative_errors=((newvols-vols)/vols).tolist(),energy_jump=e1-e0,relative_energy_jump=(e1-e0)/e0,
            vertex_displacement_scaled=displacement/L,normal_displacement_scaled=normal/L,sampled_surface_distance_scaled=distance/L,
            rigid_motion_error_scaled=rigid_error/L,base_audit=base,candidate_audit=checked,gates=gates,passed=all(gates.values()),candidate_sha256=sha(mesh))
        print(name,json.dumps(gates),'quality',q1,flush=True)
    report['pins_after']={p:sha(p) for p in before}; report['pins_unchanged']=report['pins_after']==before
    report['all_passed']=report['pins_unchanged'] and all(c['passed'] for c in report['cases'].values())
    with (output/'result.json').open('x') as f: json.dump(report,f,indent=2,sort_keys=True,allow_nan=False); f.write('\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--root',default=str(ROOT)); p.add_argument('--output',required=True)
    args=p.parse_args(); run(args.root,args.output)
