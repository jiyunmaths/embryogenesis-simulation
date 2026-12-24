"""Independent saved-array audit of the fixed receptor-input mechanism matrix."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def audit(root):
    root=Path(root)
    cfg=json.loads((root/'registration.json').read_text())
    result=json.loads((root/'result.json').read_text())
    initial=dict(np.load(root/'initial.npz'))
    parent_root=Path(cfg['parent']['root'])
    parent=dict(np.load(parent_root/'initial.npz'))
    checks=[]
    def check(name,condition):checks.append(dict(name=name,passed=bool(condition)))
    for f,h in cfg['parent']['hashes'].items():check('parent/'+f,digest(parent_root/f)==h)
    check('registration',digest(root/'registration.json')==result['protocol_sha256'])
    for f,h in result['artifact_hashes'].items():check('artifact/'+f,digest(root/f)==h)
    for f,h in json.loads((root/'sources.json').read_text()).items():
        check('snapshot/'+f,digest(root/'source'/Path(f).name)==h)
        check('live/'+f,digest(Path(__file__).resolve().parents[2]/f)==h)
    check('same IDs',np.array_equal(initial['ids'],parent['ids']) and initial['ids'].tolist()==result['population_ids'])
    check('same sites',np.array_equal(initial['sites'],parent['sites']))
    for c in range(2):
        for b,source in enumerate(cfg['branch_parent']):
            for k in ('x','F','left','right','alive'):
                check(f'initial/{c}/{b}/{k}',np.array_equal(initial[k][c,:,b],parent[k][:,source]))
    declared={c['name']:c for c in result['checks']}
    def decision(name,value,limit):
        rec=declared[name]
        check('gate/'+name,np.isclose(rec['value'],value,rtol=0,atol=1e-14) and rec['limit']==limit and rec['passed']==(value<=limit))
    p=cfg['parameters'];B=np.array([(p['vsg1']+p['vsg2'])/p['kdg'],(p['vsn1']+p['vsn2'])/p['kdn']])
    P=len(initial['ids'])
    computed={}
    for name in cfg['variants']:
        z=dict(np.load(root/(name+'.npz')))
        ref=dict(np.load(parent_root/('clip_'+name+'.npz')))
        invalid=(not bool(z['all_finite'])) or not all(np.isfinite(v).all() for v in z.values())
        invalid|=bool((z['state']<0).any() or (z['state'][...,3]>1).any() or (z['ligand']<0).any())
        decision(name+'/physical',invalid,0)
        same=all(np.array_equal(z[a],initial[b]) for a,b in [('initial_state','x'),('initial_ligand','F'),('left','left'),('right','right'),('alive','alive')])
        decision(name+'/same_start_map',not same,cfg['limits']['same_start'])
        check(name+'/initial noise on/off equal',np.array_equal(z['initial_state'][0],z['initial_state'][1]) and np.array_equal(z['initial_ligand'][0],z['initial_ligand'][1]))
        for a,b in ((4,1),(5,2)):
            check(f'{name}/saved sham/{a}',np.array_equal(z['state'][:,:,:,a],z['state'][:,:,:,b]) and
                  np.array_equal(z['ligand'][:,:,:,a],z['ligand'][:,:,:,b]) and
                  np.array_equal(z['window_GN'][:,:,:,a],z['window_GN'][:,:,:,b]))
        decision(name+'/sham',float(z['max_sham']),cfg['limits']['sham'])
        reference=(initial['F']*initial['alive']).sum(-1)
        residue=(z['ligand']*initial['alive']).sum(-1)-reference-z['production']+z['loss']
        scale=1+reference+z['production']+z['loss']
        check(name+'/sampled budget',(np.abs(residue)/scale).max()<=cfg['limits']['relative_ligand_budget'])
        check(name+'/reference amount',np.array_equal(reference,z['reference_amount']))
        check(name+'/nonnegative budgets',(z['production']>=0).all() and (z['loss']>=0).all())
        decision(name+'/budget',float(z['max_budget']),cfg['limits']['relative_ligand_budget'])
        decision(name+'/transport',float(z['max_transport']),cfg['limits']['transport_sum'])
        gap=max(float(np.abs(z[k][:,0,:,:4]-ref[k]).max()) for k in ('state','ligand','window_GN'))
        decision(name+'/parent_replay',gap,cfg['limits']['parent_replay'])
        mapping=0.
        for li in range(len(cfg['omega_levels'])):
            for b,donor in enumerate(cfg['input_donor']):
                source=b if donor<0 else donor
                for q in range(P):
                    h=initial['sites'][li,q,0]
                    expected=z['ligand'][:,:,li,source,q,h]
                    mapping=max(mapping,float(np.abs(expected-z['host_signal'][:,:,li,b,q]).max()))
        decision(name+'/input_mapping',mapping,0)
        hits=z['boundary_hits']
        check(name+'/boundary counters',np.issubdtype(hits.dtype,np.integer) and (hits>=0).all() and (hits<=z['steps']).all() and (z['boundary_correction']>=0).all())
        rows=[]
        for li,omega in enumerate(cfg['omega_levels']):
            times={}
            for ti,t in enumerate(cfg['readout_times']):
                w=z['window_GN'][ti,:,li]
                g,n=w[...,0]/B[0],w[...,1]/B[1]
                codes=np.full(g.shape,3,np.int8)
                codes[(n>=.8)&(g<=.1)]=0;codes[(g>=.8)&(n<=.1)]=1;codes[(g>=.25)&(n>=.25)]=2
                hc=np.array([[[int(codes[c,b,q,initial['sites'][li,q,0]]) for q in range(P)] for b in range(8)] for c in range(2)])
                hg=np.array([[[w[c,b,q,initial['sites'][li,q,0]]/B for q in range(P)] for b in range(8)] for c in range(2)])
                fractions=np.array([[[np.mean([(codes[c,b,q,initial['alive'][c,li,b,q]]==k).mean() for q in range(P)]) for k in range(4)] for b in range(8)] for c in range(2)])
                loss=(hc!=0).astype(int)
                cc={'deterministic_response':loss[1,1]-loss[1,2],
                    'noise_assistance':loss[0,1]-loss[1,1],
                    'rescue_on':loss[0,1]-loss[0,6], 'rescue_off':loss[1,1]-loss[1,6],
                    'sufficiency_on':loss[0,7]-loss[0,2], 'sufficiency_off':loss[1,7]-loss[1,2]}
                contrasts={}
                for key,values in cc.items():
                    v=values.astype(float);mean=float(v.mean());se=float(v.std(ddof=1)/np.sqrt(P))
                    contrasts[key]=dict(mean=mean,standard_error=se,populations=P,
                                       criterion_met=mean>=cfg['limits']['mechanism_fraction'] and (key=='deterministic_response' or mean>cfg['limits']['mechanism_standard_errors']*se))
                record=dict(host_codes=hc,host_loss=loss.mean(-1),host_mean_GN=hg.mean(-2),population_band_fractions=fractions)
                saved=result['rows'][name][li]['times'][str(t)]
                for key,value in record.items():check(f'{name}/{omega}/{t}/{key}',np.allclose(value,saved[key],rtol=0,atol=1e-14))
                for key,value in contrasts.items():
                    check(f'{name}/{omega}/{t}/contrast/{key}',all(np.isclose(v,saved['contrasts'][key][k],rtol=0,atol=1e-14) for k,v in value.items()))
                times[str(t)]=record
            row=result['rows'][name][li]
            count=z['boundary_hits'][:,li].sum((-2,-3));opportunities=initial['alive'][:,li].sum((-1,-2))*int(z['steps'])
            check(f'{name}/{omega}/boundary hits',np.array_equal(count,row['boundary_hits']))
            check(f'{name}/{omega}/boundary rate',np.allclose(count/opportunities[...,None],row['boundary_hit_rates'],rtol=0,atol=1e-14))
            rows.append(dict(times=times))
        computed[name]=rows
    f=h=0.
    for li,(a,b) in enumerate(zip(computed['h2'],computed['h4'])):
        for t,x in a['times'].items():
            y=b['times'][t]
            for key in ('host_loss','population_band_fractions'):f=max(f,float(np.abs(x[key]-y[key]).max()))
            h=max(h,float(np.abs(x['host_mean_GN']-y['host_mean_GN']).max()))
            actual=((x['host_codes']==0)!=(y['host_codes']==0)).sum(-1)
            saved=next(v for v in result['timestep']['paired_disagreements'] if v['omega']==cfg['omega_levels'][li] and v['time']==t)
            check(f'disagreements/{li}/{t}',np.array_equal(actual,saved['host_loss_status_disagreements']))
    decision('timestep/fractions',f,cfg['limits']['fraction_difference'])
    decision('timestep/mean_host_GN',h,cfg['limits']['mean_normalized_host_GN_difference'])
    check('summary numerical_pass',result['numerical_pass']==all(c['passed'] for c in result['checks']))
    check('scope',result['new_developmental_histories']==0)
    return dict(passed=all(c['passed'] for c in checks),check_count=len(checks),checks=checks,
                failures=[c['name'] for c in checks if not c['passed']],result_sha256=digest(root/'result.json'),additional_integrations=0)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root');args=p.parse_args()
    result=audit(args.root)
    (Path(args.root)/'independent_audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k:result[k] for k in ('passed','check_count','failures')}))
    if not result['passed']:raise SystemExit(1)
