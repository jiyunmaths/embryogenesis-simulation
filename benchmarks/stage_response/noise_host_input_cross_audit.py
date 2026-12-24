"""Independent saved-array reader for conditional host/signal crossover."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def audit(root):
    root=Path(root);cfg=json.loads((root/'registration.json').read_text());result=json.loads((root/'result.json').read_text())
    initial=dict(np.load(root/'initial.npz'));parent_root=Path(cfg['parent']['root']);parent=dict(np.load(parent_root/'initial.npz'))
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
    P=len(initial['ids']);L=len(cfg['omega_levels'])
    for c in range(2):
        for bi,source in enumerate(cfg['parent_reference_branches']):
            for k in ('x','F','left','right','alive'):check(f'initial reference/{c}/{bi}/{k}',np.array_equal(initial['ref_'+k][c,:,bi],parent[k][c,:,source]))
            for hn in range(2):
                expected=np.array([[parent['x'][c,li,source,q,initial['sites'][li,q,0]] for q in range(P)] for li in range(L)])
                check(f'initial probe/{c}/{hn}/{bi}',np.array_equal(initial['probe_x'][c,hn,:,bi],expected))
    check('common probe starts',np.array_equal(initial['probe_x'][0],initial['probe_x'][1]) and np.array_equal(initial['probe_x'][:,0],initial['probe_x'][:,1]))
    declared={c['name']:c for c in result['checks']}
    def decision(name,value,limit):
        rec=declared[name];check('gate/'+name,np.isclose(value,rec['value'],rtol=0,atol=1e-14) and rec['limit']==limit and rec['passed']==(value<=limit))
    p=cfg['parameters'];B=np.array([(p['vsg1']+p['vsg2'])/p['kdg'],(p['vsn1']+p['vsn2'])/p['kdn']])
    computed={}
    for name in cfg['variants']:
        ref=dict(np.load(root/(name+'-reference.npz')));probe=dict(np.load(root/(name+'-probe.npz')))
        previous=dict(np.load(parent_root/(name+'.npz')))
        invalid=not all(bool(z['all_finite']) and all(np.isfinite(v).all() for v in z.values()) for z in (ref,probe))
        invalid|=any((z['state']<0).any() or (z['state'][...,3]>1).any() for z in (ref,probe)) or bool((ref['ligand']<0).any())
        decision(name+'/physical',invalid,0)
        same=np.array_equal(probe['initial_state'],initial['probe_x']) and all(np.array_equal(ref[a],initial['ref_'+b]) for a,b in [('initial_state','x'),('initial_ligand','F'),('left','left'),('right','right'),('alive','alive')])
        decision(name+'/same_start_map',not same,cfg['limits']['same_start'])
        decision(name+'/diagonal_sham',float(probe['max_diagonal']),cfg['limits']['diagonal_sham'])
        mapping=0.
        for c in range(2):
            for li in range(L):
                for bi in range(2):
                    for q in range(P):
                        h=initial['sites'][li,q,0]
                        check(f'{name}/saved diagonal/{c}/{li}/{bi}/{q}',np.array_equal(probe['state'][:,c,c,li,bi,q],ref['state'][:,c,li,bi,q,h]) and np.array_equal(probe['window_GN'][:,c,c,li,bi,q],ref['window_GN'][:,c,li,bi,q,h]))
                        mapping=max(mapping,float(np.abs(probe['input'][:,c,li,bi,q]-ref['ligand'][:,c,li,bi,q,h]).max()))
        decision(name+'/input_mapping',mapping,cfg['limits']['input_mapping'])
        gap=max(float(np.abs(ref[k]-np.take(previous[k],cfg['parent_reference_branches'],axis=3)).max()) for k in ('state','ligand','window_GN'))
        decision(name+'/parent_replay',gap,cfg['limits']['parent_replay'])
        reference=(initial['ref_F']*initial['ref_alive']).sum(-1)
        residual=(ref['ligand']*initial['ref_alive']).sum(-1)-reference-ref['production']+ref['loss']
        scale=1+reference+ref['production']+ref['loss']
        check(name+'/sampled budget',(np.abs(residual)/scale).max()<=cfg['limits']['relative_ligand_budget'])
        check(name+'/reference amount',np.array_equal(reference,ref['reference_amount']))
        decision(name+'/budget',float(ref['max_budget']),cfg['limits']['relative_ligand_budget'])
        decision(name+'/transport',float(ref['max_transport']),cfg['limits']['transport_sum'])
        for kind,z in [('ref',ref),('probe',probe)]:check(name+'/'+kind+'/boundary',np.issubdtype(z['boundary_hits'].dtype,np.integer) and (z['boundary_hits']>=0).all() and (z['boundary_hits']<=z['steps']).all() and (z['boundary_correction']>=0).all())
        rows=[]
        for li,omega in enumerate(cfg['omega_levels']):
            times={}
            for ti,t in enumerate(cfg['readout_times']):
                w=probe['window_GN'][ti,:,:,li];g,n=w[...,0]/B[0],w[...,1]/B[1]
                code=np.full(g.shape,3,np.int8);code[(n>=.8)&(g<=.1)]=0;code[(g>=.8)&(n<=.1)]=1;code[(g>=.25)&(n>=.25)]=2
                loss=(code!=0).astype(int)
                fractions=np.array([[[[(code[s,h,b]==k).mean() for k in range(4)] for b in range(2)] for h in range(2)] for s in range(2)])
                actual=dict(host_codes=code,host_loss=loss.mean(-1),mean_GN=(w/B).mean(-2),band_fractions=fractions)
                saved=result['rows'][name][li]['times'][str(t)]
                for key,v in actual.items():check(f'{name}/{omega}/{t}/{key}',np.allclose(v,saved[key],rtol=0,atol=1e-14))
                values={}
                for bi,topology in enumerate(cfg['topologies']):
                    a,b,c,d=(loss[0,0,bi],loss[0,1,bi],loss[1,0,bi],loss[1,1,bi])
                    for suffix,v in [('host_noise_noisy_input',a-b),('host_noise_noise_free_input',c-d),('signal_history_host_noise_on',a-c),('signal_history_host_noise_off',b-d),('interaction',a-b-c+d)]:values[topology+'/'+suffix]=v
                for s in range(2):
                    for h in range(2):values[f'enclosure/signal{s}/host{h}']=loss[s,h,0]-loss[s,h,1]
                flags={}
                for key,v in values.items():
                    v=v.astype(float);mean=float(v.mean());se=float(v.std(ddof=1)/np.sqrt(P))
                    outcome=abs(mean)>=cfg['limits']['mechanism_fraction'] and abs(mean)>cfg['limits']['mechanism_standard_errors']*se
                    rec=saved['contrasts'][key]
                    check(f'{name}/{omega}/{t}/contrast/{key}',np.isclose(rec['mean'],mean,rtol=0,atol=1e-14) and np.isclose(rec['standard_error'],se,rtol=0,atol=1e-14) and rec['populations']==P and rec['criterion_met']==outcome)
                    flags[key]=outcome
                times[str(t)]=dict(actual,flags=flags)
            row=result['rows'][name][li];hits=probe['boundary_hits'][:,:,li].sum(-2);opportunities=P*int(probe['steps'])
            check(f'{name}/{omega}/boundary count',np.array_equal(hits,row['boundary_hits']))
            check(f'{name}/{omega}/boundary rate',np.allclose(hits/opportunities,row['boundary_hit_rates'],rtol=0,atol=1e-14))
            rows.append(dict(times=times))
        computed[name]=rows
    f=g=0.
    for li,(a,b) in enumerate(zip(computed['h2'],computed['h4'])):
        for t,x in a['times'].items():
            y=b['times'][t]
            for key in ('host_loss','band_fractions'):f=max(f,float(np.abs(x[key]-y[key]).max()))
            g=max(g,float(np.abs(x['mean_GN']-y['mean_GN']).max()))
            rec=next(d for d in result['timestep']['details'] if d['omega']==cfg['omega_levels'][li] and d['time']==t)
            check(f'disagreements/{li}/{t}',np.array_equal(((x['host_codes']==0)!=(y['host_codes']==0)).sum(-1),rec['loss_status_disagreements']))
            check(f'criterion stability/{li}/{t}',rec['contrast_decisions_agree']==(x['flags']==y['flags']))
    decision('timestep/fractions',f,cfg['limits']['fraction_difference'])
    decision('timestep/mean_GN',g,cfg['limits']['mean_normalized_host_GN_difference'])
    check('summary numerical_pass',result['numerical_pass']==all(c['passed'] for c in result['checks']))
    check('scope',result['new_developmental_histories']==0)
    return dict(passed=all(c['passed'] for c in checks),check_count=len(checks),checks=checks,failures=[c['name'] for c in checks if not c['passed']],result_sha256=digest(root/'result.json'),additional_integrations=0)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root');args=p.parse_args();a=audit(args.root)
    (Path(args.root)/'independent_audit.json').write_text(json.dumps(a,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k:a[k] for k in ('passed','check_count','failures')}))
    if not a['passed']:raise SystemExit(1)
