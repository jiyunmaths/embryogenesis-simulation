"""Independent audit of the separately registered full numerical confirmation.

Reuses only frozen independent physical/readout primitives. The failed original
study remains failed; new trajectories never overwrite its saved artifacts.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import time
import numpy as np
from benchmarks.stage_response.local_profile_challenge_audit import (
    ARMS,FLAG_NAMES,sha,bounds,band_codes,ring_geometry,compare_output,
    source,source_targets,collect_cases,outcomes,response_rows,numerical_reconstruction,
)

def compare_original(cfg,root,new_result):
    """All480 old/new observations are diagnostic, never a rescue threshold."""
    root=Path(root);oldroot=Path(cfg['accuracy_original']['root'])
    old=json.loads((oldroot/'result.json').read_text());n=cfg['cells'];B=bounds(cfg['parameters'])
    scales=np.r_[np.tile(B,n),np.full(n,cfg['initial_ligand'])];cases=[]
    for record in sorted(new_result['cases'],key=lambda r:r['key']):
        key=record['key']
        with np.load(root/'cases'/(key+'.npz'),allow_pickle=False) as new,np.load(oldroot/'cases'/(key+'.npz'),allow_pickle=False) as before:
            cases.append(dict(key=key,max_normalized_path=float(abs((new['state'][:,:5*n]-before['state'][:,:5*n])/scales).max()),
                max_normalized_window=float(abs((new['window_GN']-before['window_GN'])/B[:2]).max())))
    names=['codes',*FLAG_NAMES,'source_sensitive']
    categorical={key:np.argwhere(np.asarray(old['readouts'][key])!=np.asarray(new_result['readouts'][key])).tolist() for key in names}
    robust={key:np.argwhere(np.asarray(old['readouts']['robust'][key])!=np.asarray(new_result['readouts']['robust'][key])).tolist()
        for key in old['readouts']['robust']}
    return dict(cases=cases,max_normalized_path=max(r['max_normalized_path'] for r in cases),
        max_normalized_window=max(r['max_normalized_window'] for r in cases),
        categorical_mismatches=categorical,robust_mismatches=robust)


def original_provenance(cfg,check):
    spec=cfg['accuracy_original'];root=Path(spec['root'])
    for name,pin in spec['hashes'].items():check('failed_original/pin/'+name,sha(root/name)!=pin)
    manifest=json.loads((root/'manifest.json').read_text())['files']
    actual={str(p.relative_to(root)) for p in root.rglob('*') if p.is_file() and p.name!='manifest.json'}
    check('failed_original/manifest_coverage',set(manifest)!=actual)
    for name,pin in manifest.items():check('failed_original/manifest/'+name,sha(root/name)!=pin)
    old=json.loads((root/'result.json').read_text());oa=json.loads((root/'independent_audit.json').read_text())
    failures=[c['name'] for c in old['numerical_checks'] if not c['passed']]
    audit_failures=[c['name'] for c in oa['numerical_checks'] if not c['passed']]
    check('failed_original/producer_failed_path_only',old['numerical_pass'] or failures!=['solver_path'])
    check('failed_original/audit_failed_path_only',oa['qualified'] or oa['numerical_pass'] or audit_failures!=['solver_path'] or not all(c['passed'] for c in oa['checks']))
    parent_cfg=json.loads((root/'registration.json').read_text())
    physical=['parameters','ligand_parameters','cells','populations','initial_ligand','source','parent','provenance',
        'arms','low_gain','high_offset','pulse_end','duration','readout_times','readout_window','sample_interval',
        'readouts','limits','maximum_integrations','maximum_segments','mothers','capacities','diffusivity','primary_solver',
        'target_selection','transport']
    for name in physical:compare_output(check,'failed_original/unchanged/'+name,cfg[name],parent_cfg[name])
    check('failed_original/no_failed_threshold_relaxation',cfg['limits']!=parent_cfg['limits'])
    repo=Path(__file__).resolve().parents[2]
    for name,pin in json.loads((root/'sources.json').read_text()).items():
        relative=Path(name)
        if relative.is_absolute():relative=relative.relative_to(repo)
        check('failed_original/snapshot/'+str(relative),sha(root/'source'/relative)!=pin)
        check('failed_original/live/'+str(relative),sha(repo/relative)!=pin)
    return old


def audit(root):
    started=time.perf_counter();root=Path(root);read=lambda name:json.loads((root/name).read_text())
    cfg,result=read('registration.json'),read('result.json');initial=dict(np.load(root/'initial.npz',allow_pickle=False))
    checks=[]
    def check(name,value,limit=0.):
        checks.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    original_provenance(cfg,check)
    check('registration_hash',sha(root/'registration.json')!=result['protocol_sha256'])
    launch=read('launch.json');check('launch/registration_hash',launch['protocol_sha256']!=sha(root/'registration.json'))
    check('launch/failed_original_root',launch['original_root']!=cfg['accuracy_original']['root'])
    check('launch/failed_original_hash',launch['original_result_sha256']!=sha(Path(cfg['accuracy_original']['root'])/'result.json'))
    for name,pin in result['artifact_hashes'].items():check('artifact/'+name,sha(root/name)!=pin)
    repo=Path(__file__).resolve().parents[2]
    for name,pin in read('sources.json').items():
        relative=Path(name)
        if relative.is_absolute():relative=relative.relative_to(repo)
        check('snapshot/'+str(relative),sha(root/'source'/relative)!=pin)
        check('live/'+str(relative),sha(repo/relative)!=pin)
    for label,spec in [('parent',cfg['parent']),*[(k,v) for k,v in cfg.get('provenance',{}).items()]]:
        parent=Path(spec['root'])
        for name,pin in spec['hashes'].items():check(label+'/pin/'+name,sha(parent/name)!=pin)
        old= json.loads((parent/'result.json').read_text());qualified=json.loads((parent/'independent_audit.json').read_text())
        check(label+'/qualified',not(old['numerical_pass'] and qualified['qualified']))
    parent=Path(cfg['parent']['root']);oldcfg=json.loads((parent/'registration.json').read_text())
    s=cfg['source'];ci=s['timestep_indices'];si=s['sample_index'];wi=s['readout_index']
    with np.load(parent/'arrays.npz',allow_pickle=False) as data:
        for field,parent_key in [('x','state'),('F','ligand'),('production','production'),('degradation','degradation')]:
            check('source/'+field,not np.array_equal(initial[field],data['divided_'+parent_key][ci,si]))
        check('source/donor_GN',not np.array_equal(initial['donor_GN'],data['divided_window_GN'][ci,wi]))
        for field,parent_key in [('ids','ids'),('capacities','capacities_divided')]:check('source/'+field,not np.array_equal(initial[field],data[parent_key]))
        check('source/timesteps',not np.array_equal(initial['source_dt'],data['dt'][ci]))
        check('source/time',data['post_times'][si]!=s['time'])
    with np.load(parent/'initial.npz',allow_pickle=False) as data:check('source/budget_origin',not np.array_equal(initial['initial_total'],data['initial_total']))
    codes,targets=source_targets(cfg,initial['donor_GN'])
    check('source/tags',not np.array_equal(initial['source_codes'],codes))
    check('source/targets',not np.array_equal(initial['targets'],targets))
    for k in ['parameters','ligand_parameters','diffusivity','populations','initial_ligand']:check('source/unchanged/'+k,cfg[k]!=oldcfg[k])
    check('bounded/source',ci!=[0,1] or si!=-1 or wi!=-1 or s['time']!=200.)
    check('bounded/cohort',cfg['populations']!=24 or cfg['cells']!=32 or not np.array_equal(initial['ids'],np.arange(24)))
    check('bounded/capacities',not np.array_equal(initial['capacities'],np.tile([.45,.55],16)) or not np.array_equal(initial['capacities'],cfg['capacities']))
    check('bounded/arms',cfg['arms']!=ARMS)
    check('bounded/cue',cfg['low_gain']!=.25 or cfg['high_offset']!=.12 or cfg['pulse_end']!=50.)
    check('bounded/clock',cfg['duration']!=150. or cfg['readout_times']!=[50.,100.,150.] or cfg['readout_window']!=10. or cfg['sample_interval']!=1.)
    check('bounded/solvers',list(cfg['solvers'])!=['BDF','Radau'] or cfg['primary_solver']!='Radau')
    check('bounded/solver_accuracy',any(v!={'method':k,'rtol':1e-11,'atol':1e-13} for k,v in cfg['solvers'].items()))
    expected_tasks=[dict(source_clock=c,pi=p,arm=a,solver=m,key=f'c{c}-{p:02d}-{a}-{m}')
        for c in range(2) for p in range(cfg['populations']) for a in ARMS for m in cfg['solvers']]
    check('launch/task_set',launch['tasks']!=expected_tasks)
    check('bounded/task_budget',len(expected_tasks)!=cfg['maximum_integrations'] or 2*len(expected_tasks)!=cfg['maximum_segments'])
    check('cases/coverage',{p.stem for p in (root/'cases').glob('*.npz')}!={t['key'] for t in expected_tasks})
    records={r['key']:r for r in result['cases']}
    check('cases/record_coverage',set(records)!={t['key'] for t in expected_tasks} or len(records)!=len(result['cases']))
    for task in expected_tasks:
        key=task['key'];record=records.get(key)
        if record is None:continue
        check('cases/record/'+key,any(record[k]!=v for k,v in task.items()) or not record['success'])
        check('cases/hash/'+key,sha(root/'cases'/(key+'.npz'))!=record['sha256'])
        check('cases/segments/'+key,len(record['segments'])!=2 or any(not(s['success'] and s['reached_end']) for s in record['segments']))
    V=np.asarray(initial['capacities']);geometry=ring_geometry(V,cfg['diffusivity']);L=geometry['delta'];K=geometry['stiffness']
    check('transport/symmetry',abs(K-K.T).max(),cfg['limits']['operator_identity'])
    check('transport/constant',abs(L@np.ones(len(V))).max(),cfg['limits']['operator_identity'])
    check('transport/conservation',abs(V@L).max(),cfg['limits']['operator_identity'])
    check('transport/conductances',abs(geometry['conductance'][np.arange(32),(np.arange(32)+1)%32]-.165).max(),cfg['limits']['operator_identity'])
    receipt=read('source_preflight.json');snapshot=read('sources.json')
    check('preflight/snapshot',sha(root/'source_preflight.json')!=snapshot['docs/local_profile_challenge_preflight.json'])
    for name,pin in receipt['input_hashes'].items():check('preflight/input/'+name,sha(root/'source'/name)!=pin)
    check('preflight/qualified',not receipt['passed'])
    compare_output(check,'preflight/targets',receipt['targets'],targets.tolist())
    compare_output(check,'preflight/source_clocks',receipt['source_clocks'],initial['source_dt'].tolist())
    compare_output(check,'preflight/ids',receipt['source_preparations'],initial['ids'].tolist())
    candidates=[np.all(codes==code,axis=0).sum(-1).tolist() for code in [1,0]]
    compare_output(check,'preflight/candidates',receipt['common_band_candidate_counts'],candidates)
    compare_output(check,'preflight/eligible',receipt['eligible_preparations'],(targets>=0).sum(-1).tolist())
    compare_output(check,'preflight/source_bands',receipt['source_band_disagreements'],np.argwhere(codes[0]!=codes[1]).tolist())
    B=bounds(cfg['parameters']);x,F=initial['x'],initial['F']
    differences=np.maximum(abs((x[0]-x[1])/B).max((1,2)),abs((F[0]-F[1])/cfg['initial_ligand']).max(-1))
    compare_output(check,'preflight/full_source_sensitivity',receipt['source_normalized_path_difference_by_preparation'],differences.tolist())
    target_differences=[]
    for direction in targets:
        target_differences.append([None if target<0 else float(max(abs((x[0,pi,target]-x[1,pi,target])/B).max(),
            abs(F[0,pi,target]-F[1,pi,target])/cfg['initial_ligand'])) for pi,target in enumerate(direction)])
    compare_output(check,'preflight/target_source_sensitivity',receipt['selected_target_normalized_source_difference'],target_differences)
    Nbound=max(float(B[1]),float(x[...,1].max()));Fbound=max(float(F.max()),float(source(cfg['ligand_parameters'],Nbound)/cfg['ligand_parameters']['kdf']))
    for name,value in dict(total_capacity=V.sum(),invariant_N_bound=Nbound,invariant_F_bound=Fbound,
            low_reception_upper_bound=cfg['low_gain']*Fbound,high_reception_lower_bound=cfg['high_offset']).items():
        compare_output(check,'preflight/'+name,receipt[name],float(value))
    inherited=abs(initial['F']@V-initial['initial_total']-initial['production']+initial['degradation'])
    scale=np.maximum.reduce([np.broadcast_to(initial['initial_total'],inherited.shape),abs(initial['production']),abs(initial['degradation'])])
    check('source/inherited_budget',float((inherited/scale).max()),cfg['limits']['relative_budget'])
    collected=collect_cases(cfg,initial,root,check)
    calculated=outcomes(cfg,initial,collected['windows'],collected['raw'],collected['signal'])
    compare_output(check,'reported/readouts',result['readouts'],calculated)
    rows,robust=response_rows(cfg,calculated)
    compare_output(check,'reported/rows',result['rows'],rows)
    compare_output(check,'reported/robust_rows',result['robust_rows'],robust)
    numerical=numerical_reconstruction(cfg,collected,calculated);produced={c['name']:c for c in result['numerical_checks']}
    check('reported/numerical_names',set(produced)!={c['name'] for c in numerical} or len(produced)!=len(result['numerical_checks']))
    for item in numerical:
        if item['name'] in produced:compare_output(check,'reported/numerical/'+item['name'],produced[item['name']],item)
    expected_pass=all(c['passed'] for c in numerical)
    check('reported/numerical_pass',result['numerical_pass']!=expected_pass)
    for key,expected in dict(complete=True,trajectory_count=len(expected_tasks),solver_segments=2*len(expected_tasks),new_developmental_histories=0,
            cue_effectiveness_is_numerical_gate=False,source_clock_sensitivity_is_numerical_gate=False).items():check('reported/'+key,result[key]!=expected)
    check('reported/ligand_bound',abs(result['endogenous_ligand_bound']-collected['Fbound']),1e-14)
    oldroot=Path(cfg['accuracy_original']['root'])
    with np.load(oldroot/'initial.npz',allow_pickle=False) as oldinitial:
        check('failed_original/initial_keys',set(initial)!=set(oldinitial.files))
        for name,value in initial.items():check('failed_original/initial/'+name,not np.array_equal(value,oldinitial[name]))
    check('failed_original/initial_byte_copy',sha(root/'initial.npz')!=sha(oldroot/'initial.npz'))
    check('failed_original/preflight_byte_copy',sha(root/'source_preflight.json')!=sha(oldroot/'source_preflight.json'))
    comparison=compare_original(cfg,root,result)
    compare_output(check,'reported/accuracy_comparison',result['accuracy_comparison'],comparison)
    old_result=json.loads((oldroot/'result.json').read_text())
    compare_output(check,'reported/original_numerical_failure',result['original_numerical_failure'],dict(root=str(oldroot),
        result_sha256=sha(oldroot/'result.json'),failed_checks=[c for c in old_result['numerical_checks'] if not c['passed']]))
    check('failed_original/producer_still_failed',json.loads((oldroot/'result.json').read_text())['numerical_pass'])
    return dict(version='local-profile-challenge-accuracy-independent-audit-v1',passed=all(c['passed'] for c in checks),
        numerical_pass=expected_pass,qualified=all(c['passed'] for c in checks) and expected_pass,
        checks=checks,numerical_checks=numerical,rows=rows,robust_rows=robust,
        source_sensitive=calculated['source_sensitive'],accuracy_comparison=comparison,
        original_remains_unqualified=True,result_sha256=sha(root/'result.json'),elapsed_seconds=time.perf_counter()-started,
        limitations='Saved source/cue/local transport/rate/window/budget/solver/response reconstruction. Source-clock sensitivity is reported separately; restoration is network-supported, not autonomous identity.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root');args=p.parse_args();result=audit(args.root)
    (Path(args.root)/'independent_audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(qualified=result['qualified'],checks=len(result['checks']),numerical_checks=len(result['numerical_checks']),
        failed=[c for c in result['checks']+result['numerical_checks'] if not c['passed']])))
    raise SystemExit(0 if result['qualified'] else 1)


