"""Independent crossover saved-array audit; no producer imports or integrations."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import time

import numpy as np


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def bounds(p):
    return np.array([(p['vsg1']+p['vsg2'])/p['kdg'],
        (p['vsn1']+p['vsn2'])/p['kdn'],
        (p['vsfr1']+p['vsfr2'])/p['kdfr'], 1.])


def drift(p, x, ligand):
    """Published four-variable equations, independently written in rational form."""
    G, N, R, E = np.moveaxis(x, -1, 0)
    h = lambda v, k, exponent: v**exponent/(k**exponent+v**exponent)
    return np.stack([
        (p['vsg1']*h(E,p['Kag1'],p['r'])+p['vsg2']*h(G,p['Kag2'],p['s']))
            /(1+(N/p['Kig'])**p['q'])-p['kdg']*G,
        (p['vsn1']/(1+(E/p['Kin1'])**p['u'])+p['vsn2']*h(N,p['Kan'],p['v']))
            /(1+(G/p['Kin2'])**p['w'])-p['kdn']*N,
        p['vsfr1']/(1+N/p['Kifr'])+p['vsfr2']*h(G,p['Kafr'],1)-p['kdfr']*R,
        p['va']*R*ligand/(p['Kd']+ligand)*(1-E)/(p['Ka']+1-E)-p['vin']*E/(p['Ki']+E)
    ], axis=-1)


def ligand_rhs(cfg, x, F):
    """Context axis is third from last in ligand arrays R,T,C,P,n."""
    l = cfg['ligand_parameters']
    N = x[..., 1]
    source = l['basal']+l['vsf']*N**l['z']/(l['Kaf']**l['z']+N**l['z'])
    result = np.empty_like(F)
    result[..., 0, :, :] = source[..., 0, :, :].mean(-1, keepdims=True)-l['kdf']*F[..., 0, :, :]
    for ci, offsets in [(1, [1]), (2, [1,2,3])]:
        field = F[..., ci, :, :]
        exchange = sum(np.roll(field,k,-1)+np.roll(field,-k,-1)-2*field for k in offsets)
        result[..., ci, :, :] = source[..., ci, :, :]-l['kdf']*field+cfg['edge_conductance']/len(offsets)*exchange
    return result


def bands(GN, B):
    g, n = np.moveaxis(GN/B[:2], -1, 0)
    return np.where((n>=.8)&(g<=.1),0,
        np.where((g>=.8)&(n<=.1),1,np.where((g>=.25)&(n>=.25),2,3)))


def wilson(k, n):
    z = 1.959963984540054
    q = k/n
    denominator = 1+z*z/n
    center = (q+z*z/(2*n))/denominator
    radius = z*np.sqrt(q*(1-q)/n+z*z/(4*n*n))/denominator
    return np.array([center-radius, center+radius])


def paired(v):
    mean = float(np.mean(v))
    error = float(np.std(v,ddof=1)/np.sqrt(v.size))
    return dict(mean=mean,standard_error=error,
        resolved=bool(abs(mean)>=.25 and abs(mean)>2*error))


def outcomes(cfg, initial, data):
    """Continuous profiles and strict bands; preparations remain the unit."""
    B = bounds(cfg['parameters'])
    codes = bands(data['window_GN'], B)
    donor = bands(initial['donor_GN'], B)
    counts = np.stack([(codes==k).sum(-1) for k in range(4)], -1)
    opposing = (counts[...,0]>=2)&(counts[...,1]>=2)
    nearly = opposing&((counts[...,0]+counts[...,1])>=12)
    donor_counts = np.stack([(donor==k).sum(-1) for k in range(4)], -1)
    donor_opposing = (donor_counts[...,0]>=2)&(donor_counts[...,1]>=2)
    retained = donor_opposing[None,None,:]&opposing.all(1)
    transitions = np.zeros(codes.shape[:1]+codes.shape[2:4]+(4,4), dtype=int)
    for ri in range(codes.shape[0]):
        for ci in range(codes.shape[2]):
            for pi in range(codes.shape[3]):
                np.add.at(transitions[ri,ci,pi],(donor[pi],codes[ri,-1,ci,pi]),1)
    normalized = data['window_GN']/B[:2]
    donor_normalized = initial['donor_GN']/B[:2]
    delta_donor = normalized-donor_normalized[None,None,None]
    delta_shared = normalized-normalized[:,:,0:1]
    return dict(codes=codes,counts=counts,opposing=opposing,nearly=nearly,
        donor_codes=donor,donor_counts=donor_counts,donor_opposing=donor_opposing,
        retained=retained,transitions=transitions,
        donor_rms=np.sqrt(np.mean(delta_donor**2,axis=(-2,-1))),
        shared_rms=np.sqrt(np.mean(delta_shared**2,axis=(-2,-1))),
        donor_max=np.max(abs(delta_donor),axis=(-2,-1)),
        shared_max=np.max(abs(delta_shared),axis=(-2,-1)),
        cell_GN_sd=normalized.std(-2))


def audit(root):
    started = time.perf_counter()
    root = Path(root)
    load = lambda name: json.loads((root/name).read_text())
    cfg, result = load('registration.json'), load('result.json')
    initial = dict(np.load(root/'initial.npz', allow_pickle=False))
    data = dict(np.load(root/'arrays.npz', allow_pickle=False))
    B = bounds(cfg['parameters'])
    limits = cfg['limits']
    checks, numeric = [], []
    def check(name,value,limit=0.):
        checks.append(dict(name=name,value=float(value),limit=float(limit),
            passed=bool(np.isfinite(value) and value<=limit)))
    def number(name,value,limit):
        numeric.append(dict(name=name,value=float(value),limit=float(limit),
            passed=bool(np.isfinite(value) and value<=limit)))
    check('registration_hash',sha(root/'registration.json')!=result['protocol_sha256'])
    parent = Path(cfg['parent']['root'])
    for name, expected in cfg['parent']['hashes'].items():
        check('parent/'+name,sha(parent/name)!=expected)
    for name, expected in result['artifact_hashes'].items():
        check('artifact/'+name,sha(root/name)!=expected)
    repository = Path(__file__).resolve().parents[2]
    for name, expected in load('sources.json').items():
        key = Path(name)
        relative = key.relative_to(repository) if key.is_absolute() else key
        check('snapshot/'+str(relative),sha(root/'source'/relative)!=expected)
        check('live/'+str(relative),sha(repository/relative)!=expected)
    parent_cfg = json.loads((parent/'registration.json').read_text())
    with np.load(parent/'arrays.npz', allow_pickle=False) as source:
        check('initial_cell_source',not np.array_equal(initial['x'],source['state'][0,99,0,2,0]))
        check('initial_ligand_source',not np.array_equal(initial['F'],source['ligand'][0,99,0,2,0]))
        check('initial_production_source',not np.array_equal(initial['production'],source['production'][0,99,0,2,0]))
        check('initial_degradation_source',not np.array_equal(initial['degradation'],source['degradation'][0,99,0,2,0]))
        check('donor_mean_source',not np.array_equal(initial['donor_GN'],source['window_GN'][0,1,0,2,0]))
        check('donor_population_ids',not np.array_equal(initial['ids'],source['ids']))
        check('parent_sample_time',float(source['times'][99])!=100.)
        parent_shared_state = source['state'][0,100:,0,2,0].copy()
        parent_shared_ligand = source['ligand'][0,100:,0,2,0].copy()
        parent_shared_production = source['production'][0,100:,0,2,0].copy()
        parent_shared_degradation = source['degradation'][0,100:,0,2,0].copy()
        parent_shared_blocks = source['block_GN'][0,100:,0,2,0].copy()
    check('initial_total_origin',abs(initial['initial_total']-cfg['cells']*parent_cfg['initial_ligand']).max(),0.)
    check('all_population_ids',not np.array_equal(initial['ids'],np.arange(cfg['populations'])))
    check('unchanged_cell_kinetics',cfg['parameters']!=parent_cfg['parameters'])
    check('unchanged_ligand_kinetics',cfg['ligand_parameters']!=parent_cfg['ligand_parameters'])
    check('unchanged_transport_strength',cfg['edge_conductance']!=parent_cfg['edge_conductance'])
    check('context_order',cfg['contexts']!=['shared','ring','degree_six'])
    check('bounded_populations',cfg['populations']!=24 or cfg['cells']!=16)
    check('all_reference_populations',cfg['references']['population_ids']!=list(range(24)))
    check('reference_methods',cfg['references']['methods']!=['BDF','Radau'])
    check('source_selection',cfg['source']!=dict(timestep_index=0,time=100.,amplitude_index=0,
        noise_index=2,context_index=0,readout_index=1))
    expected_times = np.arange(cfg['sample_interval'],cfg['duration']+cfg['sample_interval']/2,cfg['sample_interval'])
    check('observation_times',not np.array_equal(data['times'],expected_times))
    expected_dt = np.array([cfg['fine_step'],cfg['fine_step']*cfg['coarse_factor']])
    check('steps',not np.array_equal(data['steps'],np.round(cfg['duration']/expected_dt).astype(int)))
    check('timesteps',not np.array_equal(data['dt'],expected_dt))
    check('sampled_physical',not (np.isfinite(data['state']).all() and np.isfinite(data['ligand']).all()
        and (data['state']>=0).all() and (data['state'][...,3]<=1).all() and (data['ligand']>=0).all()))
    check('bounded_case_set',data['state'].shape!=(2,len(expected_times),3,cfg['populations'],cfg['cells'],4))
    indices = np.array([round(t/cfg['sample_interval'])-1 for t in cfg['readout_times']])
    old = data['old_state']
    dt = data['dt'][:,None,None,None,None,None]
    raw_new = old+dt*drift(cfg['parameters'],old,data['old_ligand'])
    new = np.maximum(raw_new,0.)
    new[...,3] = np.minimum(new[...,3],1.)
    new_F = data['old_ligand']+dt[...,0]*ligand_rhs(cfg,old,data['old_ligand'])
    check('sampled_cell_update',abs(new-data['state'][:,indices]).max(),limits['independent_update'])
    check('sampled_ligand_update',abs(new_F-data['ligand'][:,indices]).max(),limits['independent_update'])
    for ti,k in enumerate(indices+1):
        window = round(cfg['readout_window']/cfg['sample_interval'])
        check('window/'+str(ti),abs(data['window_GN'][:,ti]-data['block_GN'][:,k-window:k].mean(1)).max(),limits['window_reconstruction'])
    mass = data['ligand'].sum(-1)
    origin = np.broadcast_to(initial['initial_total'],mass.shape)
    scale = np.maximum.reduce([origin,abs(data['production']),abs(data['degradation'])])
    residual = abs(mass-origin-data['production']+data['degradation'])/scale
    check('sampled_budget',residual.max(),limits['relative_ligand_budget'])
    check('sampled_budget_below_record',max(0.,float(residual.max()-data['max_budget'].max())),1e-12)
    check('sampled_shared_spread',np.ptp(data['ligand'][:,:,0],axis=-1).max(),limits['shared_spread'])
    initial_budget = abs(initial['F'].sum(-1)-initial['initial_total']-initial['production']+initial['degradation'])
    initial_scale = np.maximum.reduce([np.broadcast_to(initial['initial_total'],initial_budget.shape),abs(initial['production']),abs(initial['degradation'])])
    check('inherited_budget',np.max(initial_budget/initial_scale),limits['relative_ligand_budget'])
    replay = max(float(abs((data['state'][0,:,0]-parent_shared_state)/B).max()),
        float(abs(data['ligand'][0,:,0]-parent_shared_ligand).max()/parent_cfg['initial_ligand']))
    replay_budget = max(float(abs(data['production'][0,:,0]-parent_shared_production).max()),
        float(abs(data['degradation'][0,:,0]-parent_shared_degradation).max()))
    replay_blocks = float(abs((data['block_GN'][0,:,0]-parent_shared_blocks)/B[:2]).max())
    check('shared_fine_replay_state',replay,limits['shared_replay'])
    check('shared_fine_replay_budget',replay_budget,limits['shared_replay'])
    check('shared_fine_replay_blocks',replay_blocks,limits['shared_replay'])
    calculated = outcomes(cfg,initial,data)
    def reported(name, value):
        actual = result[name]
        expected = np.asarray(value)
        observed = np.asarray(actual)
        check('reported/'+name,not np.array_equal(observed,expected) if expected.dtype.kind in 'biu'
            else abs(observed-expected).max(initial=0.),0. if expected.dtype.kind in 'biu' else 1e-12)
    reported('source_opposing_count',calculated['donor_opposing'].sum())
    reported('source_opposing_ids',initial['ids'][calculated['donor_opposing']])
    eligible = np.flatnonzero((calculated['donor_counts'][:,0]>0)&(calculated['donor_counts'][:,1]>0))
    reported('eligible_group_ids',initial['ids'][eligible])
    for name, key in [('retained','retained'),('opposing','opposing'),('donor_codes','donor_codes'),
            ('codes','codes'),('gn_to_shared','shared_rms'),('gn_from_donor','donor_rms')]:
        reported(name,calculated[key])
    raw = data['state'][:,indices]
    reported('full_to_shared',np.sqrt(np.mean(((raw-raw[:,:,0:1])/B)**2,axis=(-2,-1))))
    reported('full_from_donor',np.sqrt(np.mean(((raw-initial['x'])/B)**2,axis=(-2,-1))))
    separation = np.empty((2,len(indices),3,len(eligible),2))
    for j,pi in enumerate(eligible):
        donor = calculated['donor_codes'][pi]
        cell_windows = data['window_GN'][:,:,:,pi]
        separation[:,:,:,j]=(cell_windows[:,:,:,donor==1].mean(-2)-cell_windows[:,:,:,donor==0].mean(-2))/B[:2]
    reported('fixed_group_separation',separation)
    rows = {row['context']:row for row in result['rows']}
    check('reported/row_contexts',set(rows)!=set(cfg['contexts']))
    effect_decisions = np.zeros((2,len(indices),3),dtype=bool)
    for ci,context in enumerate(cfg['contexts']):
        for ri, row in enumerate(rows[context]['steps']):
            prefix = f'reported/{context}/{ri}/'
            expected_retained = int(calculated['retained'][ri,ci].sum())
            check(prefix+'retained',row['retained_count']!=expected_retained)
            check(prefix+'opposing',not np.array_equal(row['opposing_counts'],calculated['opposing'][ri,:,ci].sum(-1)))
            late = (~calculated['donor_opposing']&calculated['opposing'][ri,-1,ci]).sum()
            check(prefix+'late_formation',row['late_formation_count']!=int(late))
            fractions = calculated['counts'][ri,:,ci].mean(-2)/cfg['cells']
            check(prefix+'fractions',abs(np.asarray(row['band_fractions'])-fractions).max(),1e-12)
            check(prefix+'transitions',not np.array_equal(row['transitions'],calculated['transitions'][ri,ci]))
            for ti, effect in enumerate(row['context_effect']):
                values = calculated['shared_rms'][ri,ti,ci]
                mean = float(values.mean())
                error = float(values.std(ddof=1)/np.sqrt(len(values)))
                decision = mean>=.03 and mean>2*error
                check(prefix+f'effect/{ti}',max(abs(mean-effect['mean']),abs(error-effect['standard_error']),
                    float(decision!=effect['resolved'])),1e-12)
                effect_decisions[ri,ti,ci] = decision
    # Qualification gates use only declared limits and observable saved arrays.
    number('physical',not data['all_physical'].all(),0.)
    for key,limit in [('max_budget','relative_ligand_budget'),('max_transport','transport_sum'),('max_shared','shared_spread')]:
        number(key,data[key].max(),limits[limit])
    number('zero_projection',abs(data['correction']).max(),limits['projection'])
    number('source_uniform_ligand',np.ptp(initial['F'],axis=-1).max(),0.)
    number('fine_coarse_full_sampled_state',max(float(abs((data['state'][0]-data['state'][1])/B).max()),
        float(abs(data['ligand'][0]-data['ligand'][1]).max()/cfg['initial_ligand'])),limits['fine_coarse_state'])
    number('fine_coarse_cell_window',abs((data['window_GN'][0]-data['window_GN'][1])/B[:2]).max(),limits['fine_coarse_window'])
    fractions = calculated['counts'].mean(-2)/cfg['cells']
    number('fine_coarse_band_fractions',abs(fractions[0]-fractions[1]).max(),limits['fine_coarse_band_fraction'])
    number('fine_coarse_retained_flags',np.count_nonzero(calculated['retained'][0]!=calculated['retained'][1]),0.)
    number('fine_coarse_opposing_flags',np.count_nonzero(calculated['opposing'][0]!=calculated['opposing'][1]),0.)
    number('fine_coarse_effect_decisions',np.count_nonzero(effect_decisions[0]!=effect_decisions[1]),0.)
    parent_replays = dict(state=float(abs(data['state'][0,:,0]-parent_shared_state).max()),
        ligand=float(abs(data['ligand'][0,:,0]-parent_shared_ligand).max()),
        block_GN=float(abs(data['block_GN'][0,:,0]-parent_shared_blocks).max()),
        production=float(abs(data['production'][0,:,0]-parent_shared_production).max()),
        degradation=float(abs(data['degradation'][0,:,0]-parent_shared_degradation).max()))
    for name,value in parent_replays.items():
        number('shared_replay/'+name,value,limits['shared_replay'])
        check('reported/replay/'+name,abs(result['replay'][name]-value),1e-12)
    reference_paths = [root/f'reference-{pi}-{context}-{method}.json'
        for pi in cfg['references']['population_ids'] for context in cfg['contexts']
        for method in cfg['references']['methods']]
    check('reference_file_set',{p.name for p in root.glob('reference-*.json')}!={p.name for p in reference_paths})
    references = {}
    n = cfg['cells']
    state_scales = np.r_[np.tile(B,n),np.full(n,cfg['initial_ligand'])]
    augmented_scales = np.r_[state_scales,np.tile(B[:2],n)*cfg['duration'],
        np.full(2,n*cfg['initial_ligand'])]
    reference_state = reference_window = reference_solver = reference_budget = 0.
    for path in reference_paths:
        ref = json.loads(path.read_text())
        pi,context,method = ref['population_id'],ref['context'],ref['method']
        key = (pi,context,method)
        check('reference/key/'+path.name,path.name!=f'reference-{pi}-{context}-{method}.json')
        number('reference_success/'+str((pi,cfg['contexts'].index(context),method)),not ref['success'],0.)
        expected_times = np.r_[0.,data['times']]
        check('reference/times/'+path.name,not np.array_equal(ref['times'],expected_times))
        values = np.asarray(ref['state'])
        check('reference/shape/'+path.name,values.shape!=(len(expected_times),7*n+2))
        initial_augmented = np.r_[initial['x'][pi].ravel(),initial['F'][pi],np.zeros(2*n),
            initial['production'][pi],initial['degradation'][pi]]
        check('reference/initial/'+path.name,abs(values[0]-initial_augmented).max(),0.)
        check('reference/finite/'+path.name,not np.isfinite(values).all())
        check('reference/physical/'+path.name,not ((values[:,:5*n]>=0).all()
            and (values[:,3:4*n:4]<=1).all()))
        references[key] = values
        ci = cfg['contexts'].index(context)
        sampled = np.concatenate([data['state'][:,:,ci,pi].reshape(2,len(data['times']),4*n),
            data['ligand'][:,:,ci,pi]],-1)
        reference_state = max(reference_state,float(abs((sampled-values[None,1:,:5*n])/state_scales).max()))
        for ti,t in enumerate(cfg['readout_times']):
            end = round(t/cfg['sample_interval'])
            start = round((t-cfg['readout_window'])/cfg['sample_interval'])
            continuous = ((values[end,5*n:7*n]-values[start,5*n:7*n])/cfg['readout_window']).reshape(n,2)
            reference_window = max(reference_window,float(abs((data['window_GN'][:,ti,ci,pi]-continuous)/B[:2]).max()))
        amount = values[:,4*n:5*n].sum(-1)
        production, degradation = values[:,-2], values[:,-1]
        origin = float(initial['initial_total'][pi])
        scale = np.maximum.reduce([np.full(len(values),origin),abs(production),abs(degradation)])
        reference_budget = max(reference_budget,float((abs(amount-origin-production+degradation)/scale).max()))
    reference_solver_budget = 0.
    for pi in cfg['references']['population_ids']:
        for context in cfg['contexts']:
            values = references[(pi,context,'BDF')]
            other = references[(pi,context,'Radau')]
            reference_solver = max(reference_solver,float(abs((values[:,:7*n]-other[:,:7*n])/augmented_scales[:7*n]).max()))
            reference_solver_budget = max(reference_solver_budget,float(abs((values[:,-2:]-other[:,-2:])/augmented_scales[-2:]).max()))
    check('reference_solver_cumulative_amounts',reference_solver_budget,limits['reference_solver_difference'])
    number('full_reference_paths',reference_state,limits['reference_state'])
    number('reference_GN_windows',reference_window,limits['reference_window'])
    number('BDF_Radau_agreement',reference_solver,limits['reference_solver_difference'])
    number('reference_budget',reference_budget,limits['reference_budget'])
    produced = {c['name']:c for c in result['checks']}
    check('numeric_gate_names',set(produced)!=set(c['name'] for c in numeric))
    for c in numeric:
        other = produced[c['name']]
        check('numeric_gate/'+c['name'],max(abs(c['value']-other['value']),abs(c['limit']-other['limit']),
            float(c['passed']!=other['passed'])),1e-12)
    check('reported_reference_count',result['reference_count']!=len(reference_paths))
    check('reported_populations',result['populations']!=cfg['populations'])
    check('no_new_developmental_histories',result['new_developmental_histories']!=0)
    check('producer_complete',not result['complete'])
    numeric_pass = all(c['passed'] for c in numeric)
    check('numerical_pass_flag',result['numerical_pass']!=numeric_pass)
    return dict(version='progenitor-transport-crossover-independent-audit-v1',
        passed=all(c['passed'] for c in checks),numerical_pass=numeric_pass,
        qualified=all(c['passed'] for c in checks) and numeric_pass,
        checks=checks,numerical_checks=numeric,
        result_sha256=sha(root/'result.json'),elapsed_seconds=time.perf_counter()-started,
        limitations='No additional integrations. Saved updates, windows, inherited budgets, common-state mapping and classifications are independently reconstructed; unsaved all-step maxima remain producer records.')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',nargs='?')
    parser.add_argument('--root',dest='root_option')
    args = parser.parse_args()
    root = args.root_option or args.root
    if root is None:
        parser.error('root is required')
    result = audit(root)
    (Path(root)/'independent_audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(passed=result['passed'],numerical_pass=result['numerical_pass'],qualified=result['qualified'],checks=len(result['checks']),
        failed=[c for c in result['checks'] if not c['passed']])))
    raise SystemExit(0 if result['passed'] else 1)
