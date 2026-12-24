"""Saved-data audit of the post-result high-tension extension.

Reads the two extension paths and their pinned v2 parent. No mechanics or clock
producer functions are imported. Sampled comparisons do not establish mesh,
collision, event, or biological qualification.
"""
import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('force_clock_audit_v2',HERE/'audit_saved_v2.py')
v2=importlib.util.module_from_spec(spec);spec.loader.exec_module(v2)
base=v2.base


def compare_parent_prefix(root, parent, name):
    """Compare actual saved observation arrays; never replace partial data."""
    with np.load(root/(name+'.npz'),allow_pickle=False) as z: child={k:np.array(z[k]) for k in z.files}
    with np.load(parent/(name+'.npz'),allow_pickle=False) as z: previous={k:np.array(z[k]) for k in z.files}
    keys=('initial_vertices','cell_faces_0','cell_faces_1','interface_faces','target_volumes')
    same_initial=all(np.array_equal(child[k],previous[k]) for k in keys)
    common=np.intersect1d(child['times'],previous['times'])
    if len(common)==0 or common[0]!=0 or np.any(np.diff(common)!=.25):
        raise ValueError(f'{name}: mismatched parent observations')
    child_idx=np.searchsorted(child['times'],common); parent_idx=np.searchsorted(previous['times'],common)
    x,y=child['states'][child_idx],previous['states'][parent_idx]
    return {'initial_topology_equal':same_initial, 'count':len(common), 'first_time':float(common[0]),
        'last_time':float(common[-1]), 'full_parent_observation_coverage':bool(np.array_equal(common,previous['times'])),
        'all_observation_states_bitwise_equal':bool(np.array_equal(x,y)),
        'maximum_vertex_distance':float(np.max(np.linalg.norm(x-y,axis=2)))}


def terminal_failure_details(root, name, item):
    with np.load(root/item['filename'],allow_pickle=False) as z:
        a={k:np.array(z[k]) for k in z.files}
    attempts=a['attempt_diagnostics__step']==item['accepted_steps']
    result={'uncommitted_attempt_count':int(attempts.sum())}
    if attempts.any():
        result.update(rejected_count=int(np.count_nonzero(~a['attempt_diagnostics__accepted'][attempts])),
            attempted_dt_min=float(np.min(a['attempt_diagnostics__dt'][attempts])),
            attempted_dt_max=float(np.max(a['attempt_diagnostics__dt'][attempts])),
            reasons=sorted(set(a['attempt_diagnostics__reason'][attempts].tolist())),
            minimum_predictor_quality=float(np.min(a['attempt_diagnostics__minimum_triangle_quality'][attempts])),
            maximum_predictor_quality=float(np.max(a['attempt_diagnostics__minimum_triangle_quality'][attempts])))
    shared=a['interface_faces']; keys={tuple(sorted(face)) for face in shared.tolist()}
    faces=[]; labels=[]
    for cell_key in ('cell_faces_0','cell_faces_1'):
        for face in a[cell_key]:
            if tuple(sorted(face.tolist())) not in keys:
                faces.append(face);labels.append(cell_key)
    for face in shared:faces.append(face);labels.append('interface')
    faces=np.asarray(faces); x=a['final_vertices']; q=x[faces]
    edge2=np.sum((q[:,1]-q[:,0])**2,axis=1)+np.sum((q[:,2]-q[:,1])**2,axis=1)+np.sum((q[:,0]-q[:,2])**2,axis=1)
    quality=2*np.sqrt(3)*np.linalg.norm(np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0]),axis=1)/edge2
    index=int(np.argmin(quality)); shared_vertices=np.unique(shared)
    result.update(reconstructed_minimum_quality=float(quality[index]),
        minimum_quality_face=faces[index].tolist(), minimum_quality_face_kind=labels[index],
        face_shared_interface_vertex_count=int(np.count_nonzero(np.isin(faces[index],shared_vertices))))
    return result


def review(root):
    root=Path(root)
    result=json.loads((root/'result.json').read_text());manifest=json.loads((root/'manifest.json').read_text())
    if result['version']!='curved-contact-force-extension-v1' or manifest['version']!=result['version']:
        raise ValueError('wrong result or manifest version')
    cases=result['cases']; expected={'high_dt010','high_dt020'}
    if set(cases)!=expected or result['operational_errors'] or not result['all_paths_recorded']:
        raise ValueError('missing paths or operational failure')
    if (not result['sources_unchanged'] or manifest['source_hashes']!=result['sources_before']
            or result['sources_before']!=result['sources_after'] or len(manifest['source_hashes'])!=14):
        raise ValueError('source manifest mismatch')
    if (not result['parent_unchanged'] or manifest['parent_hashes']!=result['parent_before']
            or result['parent_before']!=result['parent_after'] or len(manifest['parent_hashes'])!=3):
        raise ValueError('parent manifest mismatch')
    parent=Path(manifest['parent'])
    required={parent/'result.json',parent/'high_dt010.npz',parent/'high_dt020.npz'}
    if {Path(p) for p in manifest['parent_hashes']} != required:
        raise ValueError('parent manifest does not pin the exact three required files')
    for path,digest in {**manifest['source_hashes'],**manifest['parent_hashes']}.items():
        if base.sha(Path(path))!=digest:raise ValueError('pinned source/parent differs: '+path)
    parent_result=json.loads((parent/'result.json').read_text())
    if parent_result.get('version')!='curved-contact-force-clock-pilot-v2':raise ValueError('wrong parent')
    for name in expected:
        if parent_result['cases'][name]['sha256']!=manifest['parent_hashes'][str(parent/(name+'.npz'))]:
            raise ValueError('parent output hash differs from parent result')
    reports={};clocks={};prefix={};terminal={}
    for name,item in sorted(cases.items()):
        reports[name]=base.audit_case(root,name,item)
        clocks[name]=v2.check_clock(root,name,item)
        prefix[name]=compare_parent_prefix(root,parent,name)
        terminal[name]=terminal_failure_details(root,name,item)
    matched=v2.matched_coarse_fine(root,'high',cases)
    checks={'clock_valid':all(row['clock_valid'] for row in reports.values()),
        'all_state_energy_reconstruction':max(row['maximum_saved_energy_error'] for row in reports.values())<1e-10,
        'all_state_energy_nonincreasing':max(row['maximum_energy_increase'] for row in reports.values())<1e-10,
        'all_state_volume_error_small':max(row['max_volume_relative_error'] for row in reports.values())<1e-10,
        'parent_observations_equal':all(p['initial_topology_equal'] and p['all_observation_states_bitwise_equal'] for p in prefix.values())}
    return {'scope':'post-result high-tension fixed-bond extension; no collision or topology certificate',
        'manifest_sha256':base.sha(root/'manifest.json'),'result_sha256':base.sha(root/'result.json'),
        'source_pins_verified':len(manifest['source_hashes']), 'parent_pins_verified':manifest['parent_hashes'],
        'checks':checks, 'saved_data_audit_pass':all(checks.values()),
        'partial_cases':[name for name,row in reports.items() if not row['complete']],
        'cases':reports, 'exact_clocks':clocks, 'parent_prefix_comparisons':prefix, 'terminal_attempts_and_mesh':terminal,
        'matched_observations':matched,
        'qualification':'Outputs remain exploratory; no preregistered convergence, collision, contact-loss or biological outcome is established.'}


def main():
    p=argparse.ArgumentParser();p.add_argument('--root',required=True);p.add_argument('--output',required=True);args=p.parse_args()
    result=review(args.root)
    with Path(args.output).open('x') as f:json.dump(result,f,indent=2,allow_nan=False,sort_keys=True);f.write('\n')
    print(json.dumps({'saved_data_audit_pass':result['saved_data_audit_pass'],'partial_cases':result['partial_cases']}))


if __name__=='__main__':main()
