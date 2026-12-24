"""Independent exact-clock audit of the post-result bonded-doublet pilot.

Reuses the v1 literal mesh/journal reader; does not import producer mechanics
or clock functions. No collision, contact-loss, or biological validation.
"""
import argparse
from fractions import Fraction
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import struct

import numpy as np

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('force_saved_v1_reader',HERE/'audit_saved.py')
base=importlib.util.module_from_spec(spec);spec.loader.exec_module(base)


def read_fraction(record, prefix):
    numerator,denominator=record[prefix+'_numerator'],record[prefix+'_denominator']
    if not isinstance(numerator,str) or not isinstance(denominator,str):
        raise ValueError('fraction components must be strings')
    n,d=int(numerator),int(denominator)
    if str(n)!=numerator or str(d)!=denominator or d<=0:
        raise ValueError('fraction components are noncanonical')
    value=Fraction(n,d)
    if str(value.numerator)!=numerator or str(value.denominator)!=denominator:
        raise ValueError('fraction is not reduced')
    return value


def validate_clock_step(before, step, clock_state, stored_time, index, max_dt):
    h=float(step['accepted_dt']); requested=float(step['requested_dt'])
    if not (0 < h <= requested <= max_dt):raise ValueError('invalid physical or requested dt')
    if step['time_before']!=float(before):raise ValueError('previous clock does not match exact accepted sum')
    exact=before+Fraction.from_float(h)
    if read_fraction(step,'physical_time')!=exact:raise ValueError('physical time does not equal sum of accepted dt')
    shown=float(exact)
    if step['endpoint_after'] != shown or stored_time != shown or shown <= float(before):
        raise ValueError('stored displayed endpoint does not match accepted sum')
    native=float(before)+h
    if native!=step['native_endpoint'] or native<=float(before):raise ValueError('native time mismatch')
    if step['accumulated_endpoint_correction'] != shown-native:raise ValueError('clock correction mismatch')
    if read_fraction(step,'representation_error') != Fraction.from_float(shown)-exact:
        raise ValueError('exact representation residual mismatch')
    target=float(step['observation_endpoint'])
    if shown>target or step['observation_reached'] != (shown==target):
        raise ValueError('invalid target crossing or observation flag')
    if (clock_state.get('schema')!='vertex-physical-clock-v1' or clock_state.get('accepted_steps')!=index
            or clock_state.get('origin_hex')!=0.0.hex() or clock_state.get('displayed_time_hex')!=shown.hex()
            or read_fraction(clock_state,'physical_time')!=exact):
        raise ValueError('serialized clock state disagrees with exact accepted sum')
    return exact


def check_clock(root, case, item):
    with np.load(root/item['filename'],allow_pickle=False) as z:
        a={k:np.array(z[k]) for k in z.files}
    clock_keys=[k.removeprefix('clock_diagnostics__') for k in a if k.startswith('clock_diagnostics__')]
    required={'time_before','requested_dt','accepted_dt','observation_endpoint','native_endpoint','endpoint_after',
        'accumulated_endpoint_correction','physical_time_numerator','physical_time_denominator',
        'representation_error_numerator','representation_error_denominator','observation_reached'}
    if set(clock_keys)!=required:raise ValueError(f'{case}: missing clock columns')
    steps=len(a['diagnostics__accepted_dt'])
    if any(len(a['clock_diagnostics__'+key]) != steps for key in clock_keys):raise ValueError('clock column length mismatch')
    exact=Fraction(0); accepted=0; terminal=False; corrections=[]
    with (root/item['journal']).open('rb') as stream:
        while True:
            head=stream.read(40)
            if not head:break
            if len(head)!=40:raise ValueError('truncated clock journal')
            size=struct.unpack('>Q',head[:8])[0]
            if size>10_000_000:raise ValueError('invalid journal size')
            raw=stream.read(size)
            if len(raw)!=size or hashlib.sha256(raw).digest()!=head[8:]:raise ValueError('corrupt clock journal')
            with np.load(io.BytesIO(raw),allow_pickle=False) as record:
                meta=json.loads(str(record['metadata']))
            event=meta['event']
            if event=='initial':
                state=meta['clock_state']
                if read_fraction(state,'physical_time') != 0 or state.get('accepted_steps')!=0:
                    raise ValueError('bad initial exact clock')
            elif event=='accepted':
                accepted+=1
                row=meta['clock_step']
                for key in required:
                    if a['clock_diagnostics__'+key][accepted-1]!=row[key]:
                        raise ValueError(f'{case}: clock journal/column mismatch {key}')
                if row['accepted_dt']!=a['diagnostics__accepted_dt'][accepted-1]:
                    raise ValueError('clock and mechanics dt differ')
                exact=validate_clock_step(exact,row,meta['clock_state'],a['internal_times'][accepted],accepted,item['maximum_dt'])
                corrections.append(row['accumulated_endpoint_correction'])
            elif event in ('finished','stopped','aborted'):
                state=meta['clock_state']; terminal=True
                if (read_fraction(state,'physical_time')!=exact or state.get('accepted_steps')!=accepted
                        or state.get('displayed_time_hex')!=float(exact).hex()):
                    raise ValueError('terminal exact clock mismatch')
            else:raise ValueError('unknown journal event')
    if accepted!=steps or not terminal:raise ValueError('clock journal count/terminal mismatch')
    metadata=json.loads(str(a['result_metadata_json']))
    state=metadata['clock_state']
    if state!=item['clock_state'] or read_fraction(state,'physical_time')!=exact or state['accepted_steps']!=steps:
        raise ValueError('result clock state mismatch')
    return {'steps_verified':steps, 'exact_physical_time_numerator':str(exact.numerator),
        'exact_physical_time_denominator':str(exact.denominator),
        'final_display':float(exact), 'maximum_display_correction':max(map(abs,corrections),default=0.),
        'minimum_accepted_dt':float(np.min(a['diagnostics__accepted_dt'])) if steps else None}


def interface_and_energy(a):
    faces=a['interface_faces'];cells=[a['cell_faces_0'],a['cell_faces_1']]
    shared={tuple(sorted(face)) for face in faces.tolist()}
    free=np.concatenate([np.asarray([face for face in cell if tuple(sorted(face.tolist())) not in shared]) for cell in cells])
    metadata=json.loads(str(a['result_metadata_json']))
    return faces,free


def matched_coarse_fine(root,material,summary):
    fine_name,coarse_name=material+'_dt010',material+'_dt020'
    with np.load(root/(fine_name+'.npz'),allow_pickle=False) as z: f={k:np.array(z[k]) for k in z.files}
    with np.load(root/(coarse_name+'.npz'),allow_pickle=False) as z: c={k:np.array(z[k]) for k in z.files}
    tf,tc=f['times'],c['times']; common=np.intersect1d(tf,tc)
    if not len(common) or common[0]!=0 or np.any(np.diff(common)!=.25):raise ValueError('observations are not matched 0.25 clocks')
    def samples(z,t):
        idx=np.searchsorted(z['times'],t)
        return z['states'][idx]
    xf,xc=samples(f,common),samples(c,common)
    fi,ff=interface_and_energy(f);ci,cf=interface_and_energy(c)
    def measure(x,shared,free,gamma):
        def areas(faces):
            q=x[:,faces]
            return np.linalg.norm(np.cross(q[:,:,1]-q[:,:,0],q[:,:,2]-q[:,:,0]),axis=2).sum(axis=1)/2
        ai=areas(shared);return ai,areas(free)+gamma*ai
    gamma=summary[fine_name]['gamma_contact']
    if gamma!=summary[coarse_name]['gamma_contact']:raise ValueError('matched material parameters differ')
    af,ef=measure(xf,fi,ff,gamma);ac,ec=measure(xc,ci,cf,gamma)
    return {'count':len(common),'first_time':float(common[0]),'last_time':float(common[-1]),
        'maximum_absolute_area_difference':float(np.max(abs(af-ac))),
        'maximum_absolute_energy_difference':float(np.max(abs(ef-ec))),
        'maximum_vertex_distance':float(np.max(np.linalg.norm(xf-xc,axis=2))),
        'fine_final_common_area':float(af[-1]),'coarse_final_common_area':float(ac[-1]),
        'fine_final_common_energy':float(ef[-1]),'coarse_final_common_energy':float(ec[-1])}


def review(root):
    root=Path(root)
    result=json.loads((root/'result.json').read_text()); manifest=json.loads((root/'manifest.json').read_text())
    if result['version']!='curved-contact-force-clock-pilot-v2' or manifest['version']!=result['version']:
        raise ValueError('wrong result or manifest version')
    cases=result['cases'];expected={'control_dt010','control_dt020','high_dt010','high_dt020'}
    if set(cases)!=expected or result['operational_errors'] or not result['pins_unchanged']:
        raise ValueError('missing paths, operational failure or changed pins')
    if manifest['sources']!=result['pins_before'] or result['pins_before']!=result['pins_after'] or len(manifest['sources'])!=11:
        raise ValueError('manifest/source pins disagree or incomplete')
    for path,digest in manifest['sources'].items():
        if base.sha(Path(path))!=digest:raise ValueError('current pinned source differs: '+path)
    reports={};clocks={}
    for name,item in sorted(cases.items()):
        reports[name]=base.audit_case(root,name,item)
        clocks[name]=check_clock(root,name,item)
    comparisons={name:matched_coarse_fine(root,name,cases) for name in ('control','high')}
    numerical=dict(clock_valid=all(row['clock_valid'] for row in reports.values()),
        all_state_energy_reconstruction=max(row['maximum_saved_energy_error'] for row in reports.values())<1e-10,
        all_state_energy_nonincreasing=max(row['maximum_energy_increase'] for row in reports.values())<1e-10,
        all_state_volume_error_small=max(row['max_volume_relative_error'] for row in reports.values())<1e-10)
    return {'scope':'post-result fixed-bond pilot; exact accepted clock and sampled geometry, no collision or topology certificate',
        'manifest_sha256':base.sha(root/'manifest.json'),'result_sha256':base.sha(root/'result.json'),
        'source_pins_verified':len(manifest['sources']), 'checks':numerical,
        'saved_data_audit_pass':all(numerical.values()), 'partial_cases':[name for name,row in reports.items() if not row['complete']],
        'cases':reports,'exact_clocks':clocks,'matched_observations':comparisons,
        'qualification':'Matched outputs are descriptive; no preregistered convergence, collision, contact-loss or biological outcome is established.'}


def main():
    p=argparse.ArgumentParser();p.add_argument('--root',required=True);p.add_argument('--output',required=True);args=p.parse_args()
    result=review(args.root)
    with Path(args.output).open('x') as f:json.dump(result,f,indent=2,allow_nan=False,sort_keys=True);f.write('\n')
    print(json.dumps({'saved_data_audit_pass':result['saved_data_audit_pass'],'partial_cases':result['partial_cases']}))


if __name__=='__main__':main()
