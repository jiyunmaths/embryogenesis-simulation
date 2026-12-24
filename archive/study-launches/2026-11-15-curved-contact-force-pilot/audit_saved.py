"""Independently audit persisted exploratory bonded-doublet paths.

Reads saved arrays and journal records only; no project force, geometry or
stepping functions are imported. This is not a collision certificate.
"""
import argparse
import hashlib
import io
import json
from pathlib import Path
import struct

import numpy as np


def sha(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b''):
            digest.update(chunk)
    return digest.hexdigest()


def audit_case(root, name, record):
    path, journal = root/record['filename'], root/record['journal']
    hashes = {'npz':sha(path), 'journal':sha(journal)}
    if hashes['npz'] != record['sha256'] or hashes['journal'] != record['journal_sha256']:
        raise ValueError(f'{name}: raw hash mismatch')
    with np.load(path,allow_pickle=False) as z:
        a={k:np.array(z[k]) for k in z.files}
    x,t,dt=a['internal_states'],a['internal_times'],a['diagnostics__accepted_dt']
    nd=len(dt); ntrial=len(a['attempt_diagnostics__dt'])
    if x.shape[0] != nd+1 or len(t) != nd+1 or nd != record['accepted_steps'] or ntrial != record['attempt_count']:
        raise ValueError(f'{name}: number of states or attempts inconsistent')
    sample_indices=a['sample_indices']; sample_times=a['times']
    if (len(sample_indices) != len(sample_times) or np.any(sample_indices<0) or np.any(sample_indices>=len(t))
            or not np.array_equal(x[sample_indices],a['states']) or not np.array_equal(t[sample_indices],sample_times)
            or not np.array_equal(x[-1],a['final_vertices']) or t[-1] != record['final_time']):
        raise ValueError(f'{name}: sample, final or internal data inconsistent')
    journal_records, attempt_index, accepted, terminal, mismatches = 0,0,0,None,[]
    with journal.open('rb') as stream:
        while True:
            head=stream.read(40)
            if not head:break
            if len(head)!=40:raise ValueError(f'{name}: truncated journal header')
            size=struct.unpack('>Q',head[:8])[0]
            if size>10_000_000:raise ValueError(f'{name}: invalid journal record length')
            raw=stream.read(size)
            if len(raw)!=size or hashlib.sha256(raw).digest()!=head[8:]:
                raise ValueError(f'{name}: corrupt journal record')
            with np.load(io.BytesIO(raw),allow_pickle=False) as z:
                vertices=z['vertices']; info=json.loads(str(z['metadata']))
                event=info['event']; journal_records+=1
                if event=='initial':
                    if journal_records!=1 or info['time']!=t[0] or not np.array_equal(vertices,x[0]):mismatches.append('initial')
                elif event=='accepted':
                    accepted+=1
                    if accepted>=len(t) or info['time']!=t[accepted] or not np.array_equal(vertices,x[accepted]):
                        mismatches.append('accepted-state')
                    for key,value in info['diagnostic'].items():
                        if a['diagnostics__'+key][accepted-1] != value:mismatches.append('diagnostic:'+key)
                elif event in ('finished','stopped','aborted'):
                    terminal=event
                    if info['time']!=t[-1] or not np.array_equal(vertices,x[-1]):mismatches.append('terminal')
                else:mismatches.append('unknown event')
                for trial in info['attempts']:
                    if attempt_index >= ntrial:
                        mismatches.append('too many attempts');break
                    for key,value in trial.items():
                        if a['attempt_diagnostics__'+key][attempt_index] != value:mismatches.append('attempt:'+key)
                    attempt_index+=1
    if accepted!=nd or attempt_index!=ntrial or mismatches:
        raise ValueError(f'{name}: journal mismatch {mismatches[:8]}, counts {accepted}/{nd}, {attempt_index}/{ntrial}')
    if terminal != ('finished' if record['complete'] else 'stopped'):
        raise ValueError(f'{name}: missing terminal journal event')
    cells=[a['cell_faces_0'],a['cell_faces_1']]; interface=a['interface_faces']
    shared={tuple(sorted(face)) for face in interface.tolist()}
    free=np.concatenate([np.asarray([face for face in faces if tuple(sorted(face.tolist())) not in shared]) for faces in cells])
    def geometric(vertices):
        def area(faces):
            q=vertices[faces]
            return float(np.linalg.norm(np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0]),axis=1).sum()/2)
        area_int=area(interface); energy=area(free)*record['gamma_medium']+area_int*record['gamma_contact']
        vols=[]
        for faces in cells:
            q=vertices[faces]
            vols.append(float(np.einsum('ij,ij->i',q[:,0],np.cross(q[:,1],q[:,2])).sum()/6))
        return area_int,energy,np.asarray(vols)
    measured=[geometric(v) for v in x]
    areas=np.array([row[0] for row in measured]); energies=np.array([row[1] for row in measured]); volumes=np.array([row[2] for row in measured]); target=a['target_volumes']
    volerr=float(np.max(abs(volumes/target-1)))
    saved_energy_diff=float(max(np.max(abs(energies[:-1]-a['diagnostics__energy_before'])),np.max(abs(energies[1:]-a['diagnostics__energy_after']))))
    bad_dt=bool(np.any(np.diff(t)<=0) or np.any(dt<=0) or np.any(dt>record['maximum_dt']+1e-14))
    final_sample_included=bool(sample_times[-1] == t[-1])
    return dict(raw_sha256=hashes, accepted_steps=accepted, attempts=attempt_index,
        rejected_attempts=int(np.count_nonzero(~a['attempt_diagnostics__accepted'])), journal_records=journal_records,
        terminal_event=terminal, final_time=float(t[-1]), last_sample_time=float(sample_times[-1]),
        final_state_is_sample=final_sample_included, clock_valid=not bad_dt,
        maximum_clock_step_difference=float(np.max(abs(np.diff(t)-dt))),
        last_times=t[-4:].tolist(), last_requested_dt=a['diagnostics__requested_dt'][-3:].tolist(), last_accepted_dt=dt[-3:].tolist(),
        initial_area=float(areas[0]), final_area=float(areas[-1]), relative_area_change=float(areas[-1]/areas[0]-1),
        interface_area_report_error=float(max(abs(areas[0]-record['initial_interface_area']),abs(areas[-1]-record['final_interface_area']))),
        initial_energy=float(energies[0]), final_energy=float(energies[-1]), maximum_saved_energy_error=saved_energy_diff,
        maximum_energy_increase=float(np.max(np.diff(energies))), max_volume_relative_error=volerr,
        min_reported_triangle_quality=float(min(a['diagnostics__minimum_triangle_quality'])),
        collision_checked=False, topology_changed=False, complete=record['complete'], stop_error=record['error'])


def review(root):
    root=Path(root)
    result=json.loads((root/'result.json').read_text()); manifest=json.loads((root/'manifest.json').read_text())
    cases=result['cases']; expected={'control_dt010','control_dt020','high_dt010','high_dt020'}
    if set(cases)!=expected or result['operational_errors'] or not result['pins_unchanged']:
        raise ValueError('incomplete cases, operational failure or changed pins')
    if manifest['sources']!=result['pins_before'] or result['pins_before']!=result['pins_after']:
        raise ValueError('manifest pins disagree')
    for path,digest in manifest['sources'].items():
        if sha(Path(path))!=digest:raise ValueError(f'current source pin mismatch: {path}')
    data={name:audit_case(root,name,cases[name]) for name in sorted(cases)}
    matches={}
    for material in ('control','high'):
        with np.load(root/(material+'_dt010.npz'),allow_pickle=False) as f, np.load(root/(material+'_dt020.npz'),allow_pickle=False) as c:
            i,j=np.flatnonzero(f['internal_times']==2.25),np.flatnonzero(c['internal_times']==2.25)
            if len(i)!=1 or len(j)!=1:raise ValueError('common endpoint missing')
            xf,xc=f['internal_states'][i[0]],c['internal_states'][j[0]]
            def area(x,fs):
                q=x[fs];return float(np.linalg.norm(np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0]),axis=1).sum()/2)
            matches[material]={'fine_area':area(xf,f['interface_faces']), 'coarse_area':area(xc,c['interface_faces']),
                'maximum_vertex_distance':float(np.max(np.linalg.norm(xf-xc,axis=1)))}
    checks={'source_pins':True, 'journal_and_raw_hashes':True, 'journal_records_equal_raw':True,
        'clock_advances_and_bounded':all(d['clock_valid'] for d in data.values()),
        'all_state_volume_error_small':max(d['max_volume_relative_error'] for d in data.values())<1e-10,
        'all_state_energy_reconstruction':max(d['maximum_saved_energy_error'] for d in data.values())<1e-10,
        'all_state_energy_nonincreasing':max(d['maximum_energy_increase'] for d in data.values())<1e-10}
    return {'scope':'all persisted fixed-bond doublet paths; exploratory only; no collision or continuous safety check',
        'manifest_sha256':sha(root/'manifest.json'), 'result_sha256':sha(root/'result.json'),
        'checks':checks, 'saved_data_audit_pass':all(checks.values()), 'cases':data, 'matched_at_2_25':matches,
        'clock_interpretation':'fine paths finish a 5.329070518200751e-15 requested remainder at the observation target 2.25, then trigger the 1e-8 accepted-step floor; the final state exists in internal/journal data but the observation is not appended',
        'qualification':'No force-driven topology event, contact loss, collision safety, long-trajectory temporal convergence or biological prediction is established.'}


def main():
    p=argparse.ArgumentParser();p.add_argument('--root',required=True);p.add_argument('--output',required=True);a=p.parse_args()
    result=review(a.root)
    with Path(a.output).open('x') as f:json.dump(result,f,indent=2,allow_nan=False,sort_keys=True);f.write('\n')
    print(json.dumps({'saved_data_audit_pass':result['saved_data_audit_pass'],'checks':result['checks']}))


if __name__=='__main__':main()
