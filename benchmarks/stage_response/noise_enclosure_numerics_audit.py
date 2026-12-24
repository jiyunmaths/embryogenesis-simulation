"""Independent saved-array reader; no producer/model imports or integrations."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def audit(root):
    root = Path(root)
    cfg = json.loads((root/'registration.json').read_text())
    result = json.loads((root/'result.json').read_text())
    initial = dict(np.load(root/'initial.npz'))
    parent_root = Path(cfg['parent']['root'])
    parent = dict(np.load(parent_root/'fine.npz'))
    checks = []
    def check(name, condition):
        checks.append(dict(name=name, passed=bool(condition)))
    for f, value in cfg['parent']['hashes'].items():
        check('parent/'+f, digest(parent_root/f)==value)
    check('registration', digest(root/'registration.json')==result['protocol_sha256'])
    for path, value in json.loads((root/'sources.json').read_text()).items():
        check('snapshot/'+path, digest(root/'source'/Path(path).name)==value)
        check('live/'+path, digest(Path(__file__).resolve().parents[2]/path)==value)
    for f, value in result['artifact_hashes'].items():
        check('artifact/'+f, digest(root/f)==value)
    ids = np.flatnonzero((parent['sites']>=0).all(-1).all(0))[:cfg['subset_size']]
    check('subset size', len(ids)==cfg['subset_size'])
    check('subset IDs', np.array_equal(ids, initial['ids']) and ids.tolist()==result['population_ids'])
    for key in ('sites', 'prep_state', 'prep_ligand'):
        check('parent preparation/'+key, np.array_equal(initial[key], parent[key][:, ids]))
    n = cfg['cells']
    for li in range(len(cfg['omega_levels'])):
        for pi in range(len(ids)):
            h, apart, co = initial['sites'][li, pi]
            for bi in range(4):
                x, F = initial['x'][li, bi, pi], initial['F'][li, bi, pi]
                check(f'survivor start/{li}/{bi}/{pi}', np.array_equal(x[:n], initial['prep_state'][li, pi]) and
                      np.array_equal(F[:n], initial['prep_ligand'][li, pi]))
                after = None if bi==0 else ([int(h), int(apart)] if bi==2 else [int(h), (int(h)-1)%n])
                order = list(range(n))
                if after is not None:
                    for slot, a in enumerate(after):
                        order.insert(order.index(a)+1, n+slot)
                    donor = co if bi==3 else h
                    check(f'inserted copies/{li}/{bi}/{pi}',
                          np.array_equal(x[n:], np.broadcast_to(initial['prep_state'][li, pi, donor], (2,4))) and
                          np.array_equal(F[n:], np.repeat(initial['prep_ligand'][li, pi, donor],2)))
                left, right = np.arange(n+2), np.arange(n+2)
                for j, cell in enumerate(order):
                    left[cell], right[cell] = order[j-1], order[(j+1)%len(order)]
                expected_alive = np.ones(n+2,bool)
                expected_alive[n:] = bi!=0
                check(f'graph and active cells/{li}/{bi}/{pi}', np.array_equal(left, initial['left'][li,bi,pi]) and
                      np.array_equal(right, initial['right'][li,bi,pi]) and np.array_equal(expected_alive, initial['alive'][li,bi,pi]))
    p = cfg['parameters']
    B = np.array([(p['vsg1']+p['vsg2'])/p['kdg'], (p['vsn1']+p['vsn2'])/p['kdn']])
    computed = {}
    data = {}
    declared = {c['name']:c for c in result['checks']}
    def decision(name, value, limit, lower=False):
        rec = declared[name]
        passed = value>=limit if lower else value<=limit
        check('gate/'+name, np.isclose(rec['value'],value,rtol=0,atol=1e-14) and rec['limit']==limit and rec['passed']==passed)
    for name in cfg['variants']:
        z = dict(np.load(root/(name+'.npz')))
        data[name]=z
        invalid = (not bool(z['all_finite'])) or not all(np.isfinite(v).all() for v in z.values())
        invalid |= bool((z['state']<0).any() or (z['state'][...,3]>1).any() or (z['ligand']<0).any())
        decision(name+'/physical', invalid, 0)
        same=all(np.array_equal(z[a],initial[b]) for a,b in [('initial_state','x'),('initial_ligand','F'),('alive','alive'),('left','left'),('right','right')])
        decision(name+'/common_start_map', not same, cfg['limits']['fixed_start'])
        reference=(initial['F']*initial['alive']).sum(-1)
        residual=(z['ligand']*initial['alive']).sum(-1)-reference-z['production']+z['loss']
        scale=1+reference+z['production']+z['loss']
        check(name+'/sampled ligand budget', (np.abs(residual)/scale).max()<=cfg['limits']['relative_ligand_budget'])
        check(name+'/reference amount', np.array_equal(reference,z['reference_amount']))
        check(name+'/nonnegative budgets', (z['production']>=0).all() and (z['loss']>=0).all())
        for k in ('max_budget','max_transport'):
            decision(name+('/budget' if k=='max_budget' else '/transport'),float(z[k]),cfg['limits']['relative_ligand_budget' if k=='max_budget' else 'transport_sum'])
        check(name+'/boundary counts', np.issubdtype(z['boundary_hits'].dtype,np.integer) and (z['boundary_hits']>=0).all() and
              (z['boundary_hits']<=z['steps']).all() and (z['boundary_correction']>=0).all())
        rowset=[]
        for li,omega in enumerate(cfg['omega_levels']):
            times={}
            for ti,t in enumerate(cfg['readout_times']):
                w=z['window_GN'][ti,li]
                g,v=w[...,0]/B[0],w[...,1]/B[1]
                code=np.full(g.shape,3,np.int8)
                code[(v>=.8)&(g<=.1)]=0;code[(g>=.8)&(v<=.1)]=1;code[(g>=.25)&(v>=.25)]=2
                host_codes=np.array([[int(code[b,q,initial['sites'][li,q,0]]) for q in range(len(ids))] for b in range(4)])
                host_values=np.array([[w[b,q,initial['sites'][li,q,0]]/B for q in range(len(ids))] for b in range(4)])
                fractions=np.array([[np.mean([(code[b,q,initial['alive'][li,b,q]]==k).mean() for q in range(len(ids))]) for k in range(4)] for b in range(4)])
                times[str(t)]=dict(host_loss=(host_codes!=0).mean(1),host_codes=host_codes,
                                   host_mean_GN=host_values.mean(1),population_band_fractions=fractions)
                times[str(t)]['enclosed_minus_one_side']=float(times[str(t)]['host_loss'][1]-times[str(t)]['host_loss'][2])
                saved=result['rows'][name][li]['times'][str(t)]
                for key,value in times[str(t)].items():
                    check(f'{name}/{omega}/{t}/{key}',np.allclose(value,saved[key],rtol=0,atol=1e-14))
            counts=z['boundary_hits'][li].sum((1,2))
            opportunities=initial['alive'][li].sum((1,2))*int(z['steps'])
            saved=result['rows'][name][li]
            for key,value in [('boundary_hits',counts),('boundary_hit_rates',counts/opportunities[:,None]),('boundary_correction',z['boundary_correction'][li].sum((1,2)))]:
                check(f'{name}/{omega}/{key}', np.allclose(value,saved[key],rtol=0,atol=1e-14))
            rowset.append(dict(times=times))
            last=times[str(cfg['readout_times'][-1])]
            decision(f'{name}/{omega}/effect',last['enclosed_minus_one_side'],cfg['limits']['minimum_enclosed_minus_one_side'],True)
            decision(f'{name}/{omega}/controls',max(last['host_loss'][0],last['host_loss'][3]),cfg['limits']['maximum_control_host_loss'])
        computed[name]=rowset
    gap=0.
    for ti,t in enumerate(cfg['readout_times']):
        si=round(t-cfg['insertion_time'])-1
        for key in ('state','ligand'):
            gap=max(gap,float(np.abs(data['clip_h'][key][si]-parent[key][ti][:,:,ids]).max()))
        gap=max(gap,float(np.abs(data['clip_h']['window_GN'][ti]-parent['window_GN'][ti][:,:,ids]).max()))
    decision('parent_replay',gap,cfg['limits']['parent_replay'])
    for category,a,b in [('numerical','clip_h2','clip_h4'),('boundary','clip_h4','reflect_h4')]:
        f=h=0.
        for aa,bb in zip(computed[a],computed[b]):
            for t,x in aa['times'].items():
                y=bb['times'][t]
                for key in ('host_loss','population_band_fractions'):
                    f=max(f,float(np.abs(x[key]-y[key]).max()))
                h=max(h,float(np.abs(x['host_mean_GN']-y['host_mean_GN']).max()))
        decision(category+'/fractions',f,cfg['limits']['fraction_difference'])
        decision(category+'/mean_host_GN',h,cfg['limits']['mean_normalized_host_GN_difference'])
    for category,key in [('numerical','numerical_pass'),('boundary','boundary_sensitivity_pass'),('effect','effect_direction_pass')]:
        check('summary/'+key,result[key]==all(c['passed'] for c in result['checks'] if c['category']==category))
    return dict(check_count=len(checks),passed=all(c['passed'] for c in checks),
                failures=[c['name'] for c in checks if not c['passed']], checks=checks,
                result_sha256=digest(root/'result.json'),additional_integrations=0)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root')
    args=parser.parse_args()
    result=audit(args.root)
    (Path(args.root)/'independent_audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k:result[k] for k in ('passed','check_count','failures')}))
    if not result['passed']:
        raise SystemExit(1)
