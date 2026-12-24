"""Compare completed failed and refined runs; independently replay two paths."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from embryo import identity_mode_ramp as M
from benchmarks.stage_response.identity_mode_ramp import solve_segments

old, new = map(lambda x:Path(x).resolve(),sys.argv[1:3])
r0=json.loads((old/'result.json').read_text());r1=json.loads((new/'result.json').read_text())
m0=json.loads((old/'manifest.json').read_text());m1=json.loads((new/'manifest.json').read_text())
p=json.loads(Path(m1['protocol']['parent']).read_text());cfg=m1['protocol']
hashes=lambda q:hashlib.sha256(q.read_bytes()).hexdigest()
checks=dict(original_retains_failed_gate='ligand_budget' in r0['decision']['failed_checks'] and not r0['decision']['passed'],
            original_pins_match=all(Path(k).is_file() and hashes(Path(k))==v for k,v in m0['source_hashes'].items()),
            new_pins_match=all(Path(k).is_file() and hashes(Path(k))==v for k,v in m1['source_hashes'].items()),
            new_producer_passed=r1['decision']['passed'],
            tolerance_protocol=cfg['relative_tolerance']==1e-10 and cfg['absolute_tolerance']==1e-12)
maxcell=maxsignal=0.;category_differences=[];summary_differences=[]
scales=np.array([(p['parameters']['vsg1']+p['parameters']['vsg2'])/p['parameters']['kdg'],
                 (p['parameters']['vsn1']+p['parameters']['vsn2'])/p['parameters']['kdn'],
                 (p['parameters']['vsfr1']+p['parameters']['vsfr2'])/p['parameters']['kdfr'],1.])
for rec in r1['cases']:
    key='-'.join(rec['task']);oldrec=next(x for x in r0['cases'] if x['task']==rec['task'])
    if rec['sustained_opposition']!=oldrec['sustained_opposition']:category_differences.append(key)
    summary_differences.append(max(abs(np.asarray(rec['peak_ranges'])-np.asarray(oldrec['peak_ranges']))))
    with np.load(old/'cases'/f'{key}.npz') as a,np.load(new/'cases'/f'{key}.npz') as b:
        maxcell=max(maxcell,float(np.max(abs((a['state'][:,:64]-b['state'][:,:64]).reshape(-1,16,4)/scales))))
        maxsignal=max(maxsignal,float(np.max(abs(a['state'][:,64:-2]-b['state'][:,64:-2]))))
maxgain=0.
for rec in r1['modes']:
    key='-'.join(map(str,rec['task']))
    with np.load(old/'modes'/f'{key}.npz') as a,np.load(new/'modes'/f'{key}.npz') as b:
        maxgain=max(maxgain,float(np.max(abs(a['gain']-b['gain']))))
replay=[]
for solver in ('BDF','Radau'):
    model,g=M.make_model(p,'shared'); f,j=M.functions(model,g,'shared',True)
    actual=solve_segments(f,j,M.initial(p,'shared','uniform'),solver,rtol=cfg['relative_tolerance'],atol=cfg['absolute_tolerance'])
    with np.load(new/'cases'/f'shared-ramp-uniform-{solver}.npz') as z:
        sample=float(np.max(abs(actual['state']-z['state'])))
        internal_times_equal=bool(np.array_equal(actual['internal_times'],z['internal_times']))
        internal_difference=float(np.max(abs(actual['internal_state']-z['internal_state']))) if internal_times_equal else None
        replay.append(dict(solver=solver,sampled_max_abs=sample,internal_times_equal=internal_times_equal,internal_max_abs=internal_difference,nfev_equal=bool(actual['nfev']==z['nfev'])))
checks['two_tight_tolerance_replays_match']=all(x['sampled_max_abs']<1e-13 and x['internal_times_equal'] and x['internal_max_abs']<1e-13 and x['nfev_equal'] for x in replay)
checks['contrast_categories_match_original']=not category_differences
print(json.dumps(dict(checks=checks,pass_check=all(checks.values()),original_result_sha256=hashes(old/'result.json'),refined_result_sha256=hashes(new/'result.json'),original_budget=r0['decision']['maximum_budget_error'],refined_budget=r1['decision']['maximum_budget_error'],maximum_normalized_cell_difference=maxcell,maximum_signal_absolute_difference=maxsignal,maximum_gain_absolute_difference=maxgain,maximum_peak_range_difference=max(summary_differences),replayed_tight_cases=replay,category_changes=category_differences,scope='Post-result numerical qualification only, not a new chemical cohort.'),indent=2))
