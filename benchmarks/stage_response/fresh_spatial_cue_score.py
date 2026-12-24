"""Score natural N/G formation and daughter retention on fresh 3D histories."""
from concurrent.futures import ProcessPoolExecutor
import time

import numpy as np

from . import fresh_spatial_cue_inheritance as study
from .zygote_single_cell_pulse import advance


E = study.E


def labels(values):
    n = values.shape[-1]
    return E.network(n).classify(values.reshape(-1,3*n),E.PRIMARY)


def counts(x):
    return {name:int(np.sum(x==value)) for name,value in (('N',1),('G',-1),('intermediate',0))}


def anchored(row, cue):
    order = np.argsort(row['addresses'])
    result = labels(np.asarray(row['concentrations']))[:,order]
    expected = np.array([1 if x[0]=='0' else -1 for x in np.array(row['addresses'])[order]])
    agreement = []
    for arm,dose in zip(result[1:],cue['inherited_dose'],strict=True):
        agreement.append(int(np.sum(arm==expected*np.sign(dose))) if dose else None)
    return dict(time=row['time'],counts={name:counts(x) for name,x in zip(study.ARMS,result,strict=True)},
                labels=result,opposite_cue_reversals=int(np.sum(result[1]*result[2]==-1)),
                receiving_lineage_agreement=agreement)


def sustained_coexistence(rows):
    series = [(r['time'],labels(np.asarray(r['concentrations']))) for r in rows
              if len(r['addresses'])==32 and r['time']<=study.STAGE]
    both = np.array([(np.any(x==1,axis=1)&np.any(x==-1,axis=1)) for _,x in series])
    intervals = {}
    for j,name in enumerate(study.ARMS):
        suffix = np.flatnonzero(np.logical_and.accumulate(both[::-1,j])[::-1])
        if len(suffix)==0:
            intervals[name] = None
        else:
            ix = int(suffix[0])
            intervals[name] = [None if ix==0 else series[ix-1][0],series[ix][0]]
    return intervals


def online_families(rows, events, mechanics, c):
    families = {}
    for e,m in zip(events[31:],mechanics[31:],strict=True):
        t,a,children = e['time'],m['parent_address'],m['child_addresses']
        earlier = e['ids_before'].index(m['parent'])
        later = [e['ids_after'].index(k) for k in m['children']]
        phases = []
        for side,idx in (('before',[earlier]),('after',later)):
            amounts = np.array(e['paths']['2'][side])[:,:,idx]
            volumes = np.array(e['volumes_'+side])[idx]
            phases.append(labels(amounts/(np.array([1.,1.,c['eta']])[:,None]*volumes)))
        next_rows = [next(r for r in rows if r['time']>=t+lag-1e-11) for lag in (1.,3.)]+[rows[-1]]
        delayed = []
        for row in next_rows:
            ix = [row['addresses'].index(child) for child in children]
            delayed.append(labels(np.array(row['concentrations'])[:,:,ix]))
        families[a] = dict(time=t,mother=phases[0][:,0],daughters=np.stack([phases[1],*delayed]),
                           observed_ages=[0.,*[r['time']-t for r in next_rows]])
    return families


def replay(folder, rows, events, mechanics, c, families, dt):
    """Reintegrate all three preparations, including the measured weak cue transfer."""
    cue = E.R.read(folder/'cue.json')
    initial_row = rows[0]
    eta = c['eta']
    factors = np.array([1,1,eta])[:,None,None]
    v = np.array(initial_row['volumes'])
    y = np.ascontiguousarray(np.array(initial_row['concentrations']).transpose(1,2,0)*factors*v[None,:,None])
    q,u = eta*v,(1-c['theta'])*eta*v
    initial = y[2].sum(0)
    budget = np.zeros(3)
    worst_budget = worst_log = 0.
    label_mismatches = []
    event_mismatches = []
    first_exit = np.full((64,3),np.inf)
    names = {initial_row['ids'][0]:''}
    observations = {row['time']:row for row in rows}

    def check(row,v):
        nonlocal worst_log
        current = (y/(factors*v[None,:,None])).transpose(2,0,1)
        target = np.array(row['concentrations'])
        worst_log = max(worst_log,float(np.max(abs(np.log(current/target)))))
        changed = np.argwhere(labels(current)!=labels(target))
        if len(changed):
            label_mismatches.extend([dict(time=row['time'],arm=study.ARMS[i],address=row['addresses'][j])
                                     for i,j in changed])

    checked = 0
    with np.load(folder/'native-geometry.npz') as archive:
        for i in range(64):
            geo = E.R.REF.Geometry(archive,i)
            v,g = geo.sample(geo.t[0])
            matching = {t:row for t,row in observations.items() if row['ids']==geo.ids}
            if any(t<geo.t[0]-1e-11 or t>geo.t[-1]+1e-11 for t in matching):
                raise ValueError('Observation outside its lineage epoch')
            if geo.t[0] in matching:
                check(matching[geo.t[0]],v)
                checked += 1
            ids = [(j,int(names[cell],2)) for j,cell in enumerate(geo.ids) if len(names[cell])==6]
            if ids:
                slots,addresses = np.asarray(ids).T
                expected = np.stack([families[f'{a:06b}'[:5]]['mother'] for a in addresses])

                def probe(y_i,v_i,t):
                    concentration = (y_i[:,slots]/(factors*v_i[slots][None,:,None])).transpose(2,0,1)
                    actual = labels(concentration).T
                    departed = (actual!=expected)&(expected!=0)
                    first_exit[addresses] = np.where(departed,np.minimum(first_exit[addresses],t),
                                                     first_exit[addresses])
                probe(y,v,geo.t[0])
            else:
                probe = None
            knots = sorted(set(geo.t[1:]) | {t for t in matching if t>geo.t[0]})
            for a,b in zip([geo.t[0],*knots[:-1]],knots):
                vb,gb = geo.sample(b)
                budget += advance(y,v,vb,g,gb,q,u,c,None,b-a,dt,dose_observer=probe,start_time=a)
                v,g = vb,gb
                if not np.isfinite(y).all() or y.min()<=0:
                    raise FloatingPointError('Invalid replay chemical amounts')
                worst_budget = max(worst_budget,float(abs(y[2].sum(0)-initial-budget).max()))
                if b in matching:
                    check(matching[b],v)
                    checked += 1
            if i==63:
                break
            e,m = events[i],mechanics[i]
            if e['ids_before']!=geo.ids or e['time']!=geo.t[-1] or e['ids_after']!=archive[f'ids_{i+1}'].tolist():
                raise ValueError('Mismatched transfer geometry')
            T = np.asarray(e['transfer'])
            np.testing.assert_allclose(T.sum(0),1,atol=1e-12,rtol=0)
            np.testing.assert_allclose(T@q,e['q_after'],atol=1e-12,rtol=0)
            np.testing.assert_allclose(T@u,e['u_after'],atol=1e-12,rtol=0)
            if i>=31:
                j = geo.ids.index(m['parent'])
                ng = (y[:,j:j+1]/(factors*v[j])).transpose(2,0,1)
                if not np.array_equal(labels(ng)[:,0],families[m['parent_address']]['mother']):
                    event_mismatches.append(m['parent_address'])
            y,q,u = np.ascontiguousarray(T@y),T@q,T@u
            names.update(zip(m['children'],m['child_addresses'],strict=True))
            if i==0:
                new = e['ids_after'].index(cue['ids'][0])
                old = 1-new
                y[0,new,1:] += cue['delta_child0']
                y[0,old,1:] -= cue['delta_child0']
                if y.min()<=0:
                    raise FloatingPointError('Cue makes concentration nonpositive')
    if checked!=len(rows) or worst_budget>=1e-8:
        raise ValueError('Reference observation coverage or budget failed')
    return dict(dt=dt,max_log_online=worst_log, budget=worst_budget,
                differing_labels=label_mismatches,differing_mothers=event_mismatches,
                first_exit=np.where(np.isinf(first_exit),np.nan,first_exit))


def score(seed):
    folder = study.ROOT/f'h{seed}'
    done = E.R.read(folder/'complete.json')
    if done['births']!=63 or done['time']!=study.END:
        raise ValueError('Incomplete developmental history')
    rows = [E.R.read(p) for p in sorted((folder/'observations').glob('*.json'))]
    events, mechanics = [E.R.read(folder/n) for n in ('events.json','mechanical-events.json')]
    first = next(row for row in rows if row['time']==events[30]['time'])
    t24 = next(row for row in rows if row['time']==study.STAGE)
    c = E.chemistry()
    families = online_families(rows,events,mechanics,c)
    refs = [replay(folder,rows,events,mechanics,c,families,dt) for dt in (.001875,.0009375)]
    agrees = bool(np.array_equal(np.isnan(refs[0]['first_exit']),np.isnan(refs[1]['first_exit'])))
    output = {}
    for j,name in enumerate(study.ARMS):
        output[name] = {}
        for origin,label in ((1,'N'),(-1,'G'),(0,'intermediate')):
            selected = [(a,r) for a,r in families.items() if r['mother'][j]==origin]
            kept = [a for a,r in selected if np.all(r['daughters'][:,j]==origin)]
            continuous = [a for a,_ in selected if origin and np.isnan(
                refs[1]['first_exit'][[int(a+'0',2),int(a+'1',2)],j]).all()]
            output[name][label] = dict(mothers=len(selected),retained_milestones=len(kept) if origin else None,
                    retained_continuously=len(continuous) if origin else None,
                    resolved_daughters_of_intermediate_mothers=sum(np.count_nonzero(r['daughters'][-1,j])
                          for _,r in selected) if not origin else None)
    for ref in refs:
        ref['first_exit'] = [[None if np.isnan(x) else float(x) for x in row] for row in ref['first_exit']]
    result = dict(history=seed,cue=done['cue'],last_cleavage=anchored(first,done['cue']),
                  formation=anchored(t24,done['cue']), formation_interval=sustained_coexistence(rows),
                  final_counts={name:counts(y) for name,y in zip(study.ARMS,
                               labels(np.asarray(rows[-1]['concentrations'])),strict=True)},
                  inheritance=output,families=families,references=refs,
                  chemistry_steps_agree_on_continuous_retention=agrees)
    E.write_json(folder/'assessment.json',result)
    print(seed,result['formation']['counts'],output,flush=True)
    return result


def main():
    with ProcessPoolExecutor(max_workers=3) as pool:
        pending = set(study.HISTORIES)
        results = {}
        jobs = {}
        while pending or jobs:
            for seed in sorted(pending):
                folder = study.ROOT/f'h{seed}'
                if (folder/'complete.json').is_file():
                    jobs[seed] = pool.submit(score,seed)
                elif (folder/'failure.json').is_file():
                    raise RuntimeError(f'Fresh history {seed} stopped before completion')
            pending.difference_update(jobs)
            for seed,job in list(jobs.items()):
                if job.done():
                    results[str(seed)] = job.result()
                    del jobs[seed]
            if pending or jobs:
                time.sleep(30)
    E.write_json(study.ROOT/'comparison.json',dict(histories=results,protocol_sha256=E.sha(study.PROTOCOL)))


if __name__=='__main__':
    main()
