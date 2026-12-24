"""Source-only checks of fixed parent inputs and prefix challenge eligibility."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import time

import numpy as np

from benchmarks.stage_response.identity_feedback_recovery import REPO,PROTOCOL,PRECHECK,sha,write,source_names,stage_config

EXPECTED_PARENTS={'fresh':(661,662),'endogenous':(846,847),'communication':(514,515)}


def precheck(protocol,output):
    started=time.perf_counter();protocol=Path(protocol);cfg=json.loads(protocol.read_text())
    checks=[]
    def check(name,okay,detail=None):
        checks.append(dict(name=name,value=float(not okay),limit=0.,passed=bool(okay),detail=detail))
    inventories={};prior_sources={}
    for label,spec in cfg['references'].items():
        root=Path(spec['root']);pins=dict(spec['hashes'])
        manifest=json.loads((root/'manifest.json').read_text())['files']
        for name,item in manifest.items():
            pin=item['sha256'] if isinstance(item,dict) else item
            if name in pins and pins[name]!=pin:raise ValueError('Conflicting parent pin: '+label+'/'+name)
            pins[name]=pin
        failures=[]
        for name,pin in pins.items():
            rel=Path(name)
            if rel.is_absolute() or '..' in rel.parts:raise ValueError('Unsafe parent-relative name')
            if not (root/rel).is_file() or sha(root/rel)!=pin:failures.append(name)
        check('parent_inventory/'+label,not failures,failures)
        check('parent_inventory_count/'+label,(len(manifest),len(pins))==EXPECTED_PARENTS[label])
        result=json.loads((root/'result.json').read_text());audit=json.loads((root/'independent_audit.json').read_text())
        verification=json.loads((root/'verification.json').read_text())
        check('parent_qualified/'+label,result['complete'] and result['numerical_pass'] and audit['qualified'] and verification['passed'])
        inventories[label]=dict(root=str(root),manifest_entries=len(manifest),unique_files=len(pins),
                               manifest_sha256=sha(root/'manifest.json'))
        old_sources=json.loads((root/'sources.json').read_text())
        changed=[name for name,pin in old_sources.items() if sha(REPO/name)!=pin]
        check('parent_frozen_sources/'+label,not changed,changed);prior_sources[label]=len(old_sources)
    froot=Path(cfg['references']['fresh']['root']);eroot=Path(cfg['references']['endogenous']['root'])
    f=json.loads((froot/'registration.json').read_text());e=json.loads((eroot/'registration.json').read_text())
    for key in ['parameters','ligand_parameters','initial_cell','common_signal']:
        check('fixed/'+key,cfg[key]==f[key]==e[key])
    for key in ['cells','populations','conditions','omega','fine_step','coarse_factor','noise_stop',
                'duration','sample_interval','readout_times','readout_window','initial_ligand','batches']:
        check('formation/'+key,cfg['history_replay'][key]==f['formation'][key])
    history=cfg['history_replay'];recovery=cfg['recovery']
    check('pair_swap',history['permutation']==[i^1 for i in range(24)])
    check('pair_units',history['pair_ids']==[i//2 for i in range(24)] and history['pair_clusters']==12)
    check('history_roles',history['roles']==['donor_closed_shared','self_replay','cross_replay'])
    for key in ['cells','populations','solvers','duration','division_times','division_fractions',
                'amount_fractions','rewire_start','rewire_end','permutation','diffusivity']:
        check('recovery/'+key,recovery[key]==e[key])
    check('suffix_clocks',recovery['segments']==[100.,125.,200.] and recovery['readout_times']==[100.,150.,200.])
    check('six_recovery_contexts',recovery['contexts']==['restore_birth','restore_no_birth','maintain_birth',
        'maintain_no_birth','native_birth','native_no_birth'])
    check('576_paths',2*24*6*len(recovery['solvers'])==recovery['maximum_case_paths']==576)
    check('conditional_primary',recovery['primary_effect_units']=='prefix_eligible_preparations')
    check('resources',cfg['resources']==dict(workers=4,threads_per_worker=1,address_space_per_worker_gib=8))
    from embryo.formation_history_replay import validate as validate_history
    from embryo.neighbor_recovery_factorial import validate as validate_recovery,checkpoint
    from benchmarks.stage_response.neighbor_recovery_factorial import prefix_observations,load
    validate_history(stage_config(cfg,'history_replay'));validate_recovery(stage_config(cfg,'recovery'))
    check('structural_validators',True)
    with np.load(eroot/'initial.npz',allow_pickle=False) as data:initial=dict(data)
    check('preserved_initial',sha(eroot/'initial.npz')==sha(froot/'initial.npz'))
    check('raw_initial_shape',initial['x'].shape==(2,24,16,4) and initial['F'].shape==(2,24,16))
    check('stable_N_G',[(initial['stable_codes'][ci]==code).sum() for ci in range(2) for code in (0,1)]==[143,50,143,50])
    risk_rows=[];prefix_hashes={}
    for ci in range(2):
      for solver in recovery['solvers']:
        counts={'N':0,'G':0};ids={'N':[],'G':[]}
        for pi in range(24):
            pair={}
            for context in ('local','rewired'):
                name=f'cases/c{ci}-{pi:02d}-{context}-divided-{solver}.npz'
                pair[context]=load(eroot/name);prefix_hashes[name]=sha(eroot/name)
                state,meta=checkpoint(pair[context])
                check(f'checkpoint/{ci}/{pi}/{context}/{solver}',len(meta['capacities'])==32 and state.shape==(512,))
            obs=prefix_observations(stage_config(cfg,'recovery'),initial['stable_codes'][ci,pi],pair['rewired'],pair['local'])
            for code,label in [(0,'N'),(1,'G')]:
                take=obs['eligible']&(obs['source_codes']==code);counts[label]+=int(take.sum())
                if take.any():ids[label].append(pi)
        check(f'G_risk/{ci}/{solver}',counts['G']==8 and ids['G']==recovery['prefix_eligible_G_preparations'])
        check(f'N_risk/{ci}/{solver}',counts['N']==0 and ids['N']==recovery['prefix_eligible_N_preparations'])
        risk_rows.append(dict(source_clock=ci,solver=solver,eligible_families=counts,eligible_preparation_ids=ids))
    hashes={name:sha(REPO/name) for name in source_names(include_receipt=False)}
    result=dict(version='identity-feedback-recovery-precheck-v1',passed=all(c['passed'] for c in checks),
        checks=checks,protocol_sha256=sha(protocol),scientific_source_hashes=hashes,
        reference_pins={k:v['hashes'] for k,v in cfg['references'].items()},parent_inventories=inventories,
        prior_frozen_source_counts=prior_sources,prefix_risk_rows=risk_rows,
        inspected_prefix_files=prefix_hashes,new_integrations=0,new_root_searches=0,
        elapsed_seconds=time.perf_counter()-started,
        scope='Source-only provenance and pre-intervention eligibility. All192 old prefix cases are preserved and hashed; no new suffix or formation trajectory, circuit root or forecast outcome is generated. Conditional7-preparation estimand is fixed before intervention outcomes.')
    write(output,result)
    if not result['passed']:raise ValueError('Source-only precheck failed')
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol',default=str(REPO/PROTOCOL));parser.add_argument('--output',default=str(REPO/PRECHECK))
    args=parser.parse_args();result=precheck(args.protocol,args.output)
    print(json.dumps(dict(passed=result['passed'],checks=len(result['checks']),parents=result['parent_inventories'],
                         risk=result['prefix_risk_rows'],seconds=result['elapsed_seconds'])))
