"""Independent saved-data audit of strip topology, volume, area and quality."""
import argparse
import json
from pathlib import Path

import numpy as np

from benchmarks.rim_graded_subdivision import ROOT, audit, sha
from embryo.vertex_mechanics_budgeted import VertexDoublet


def values(x,cells,interface):
    face_keys={tuple(sorted(map(int,f))) for f in interface}
    vol=[]; free_area=0.; minimum=1.
    for faces in cells:
        p=x[faces]; origin=np.mean(x[np.unique(faces)],axis=0); q=p-origin
        vol.append(float(np.einsum('ij,ij->i',q[:,0],np.cross(q[:,1],q[:,2])).sum()/6))
        cross=np.cross(p[:,1]-p[:,0],p[:,2]-p[:,0]); twice=np.linalg.norm(cross,axis=1)
        lengths=sum(np.einsum('ij,ij->i',p[:,k]-p[:,(k+1)%3],p[:,k]-p[:,(k+1)%3]) for k in range(3))
        minimum=min(minimum,float(np.min(2*np.sqrt(3)*twice/lengths)))
        free_area+=float(np.sum([a/2 for f,a in zip(faces,twice) if tuple(sorted(map(int,f))) not in face_keys]))
    p=x[interface]; shared=float(np.linalg.norm(np.cross(p[:,1]-p[:,0],p[:,2]-p[:,0]),axis=1).sum()/2)
    return np.array(vol),minimum,free_area+2.4*shared


def main():
    parser=argparse.ArgumentParser(); parser.add_argument('--static-root',required=True); parser.add_argument('--output',required=True)
    args=parser.parse_args(); static=Path(args.static_root); raw=json.loads((static/'result.json').read_text())
    if not raw['all_passed'] or not raw['pins_unchanged']: raise ValueError('static run not qualified')
    if any(sha(p)!=digest for p,digest in raw['pins_before'].items()): raise ValueError('static source/input hash changed')
    result={'static_report_sha256':sha(static/'result.json'),'independent_checks':{},'source_sha256':sha(__file__)}
    for name in ('high_dt010','high_dt020'):
        path=static/(name+'_candidate.npz')
        if sha(path)!=raw['cases'][name]['candidate_sha256']: raise ValueError('candidate hash mismatch')
        with np.load(path,allow_pickle=False) as z:
            y=z['vertices'].copy(); old=z['original_vertices'].copy(); newcells=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()]; interface=z['interface_faces'].copy()
        with np.load(ROOT/(name+'.npz'),allow_pickle=False) as z:
            if not np.array_equal(old,z['final_vertices']): raise ValueError('stored original state mismatch')
            cells=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()]
            if not np.array_equal(interface,z['interface_faces']): raise ValueError('interface changed')
        original=values(old,cells,interface); candidate=values(y,newcells,interface); c=raw['cases'][name]
        shell=audit(y,newcells,interface)
        model=VertexDoublet(y,newcells,interface,gamma_medium=1.,gamma_contact=2.4,mobility=.05,
            target_volumes=original[0],minimum_triangle_quality=.05,minimum_area_scaled=1e-10,minimum_edge_scaled=1e-8)
        weights=model.metric_weights(y)
        comparisons={'original_quality':abs(original[1]-c['base_quality'])<1e-12,
            'candidate_quality':abs(candidate[1]-c['candidate_quality'])<1e-12,
            'signed_energy_jump':abs((candidate[2]-original[2])-c['energy_jump'])<1e-12,
            'relative_volumes':np.max(np.abs((candidate[0]-original[0])/original[0]))<=1e-10,
            'closed_owners_nonintersecting':shell['passed'],
            'all_weights_positive':bool(np.all(np.isfinite(weights)) and np.min(weights)>0),
            'fixed_interface':np.array_equal(old[np.unique(interface)],y[np.unique(interface)]),
            'source_pins':all(sha(p)==h for p,h in raw['pins_before'].items())}
        result['independent_checks'][name]={k:bool(v) for k,v in comparisons.items()}
    result['passed']=all(all(v.values()) for v in result['independent_checks'].values())
    with Path(args.output).open('x') as f: json.dump(result,f,indent=2,sort_keys=True); f.write('\n')
    print(json.dumps(result['independent_checks']))


if __name__=='__main__': main()
