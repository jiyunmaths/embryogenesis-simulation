"""Measure profile formation during progressive cleavage and subsequent retention."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import time

import numpy as np

from . import fresh_division_during_formation as study
from . import fresh_spatial_cue_score as scoring


E = study.E
ARMS = study.original.ARMS


def coexistence(rows, arm, daughters_only=False):
    """First saved appearance of both profiles that lasts to the endpoint."""
    series = []
    for row in rows:
        addresses = row['addresses']
        if row['time']<study.ENTRY:
            continue
        labels = scoring.labels(np.asarray(row['concentrations']))[arm]
        if daughters_only:
            labels = labels[[len(a)==6 for a in addresses]]
        series.append((row['time'],bool(np.any(labels==1) and np.any(labels==-1))))
    last_failure = max((j for j,(_,present) in enumerate(series) if not present),default=-1)
    index = last_failure+1
    if index == len(series):
        return None
    return dict(first=series[index][0],previous=series[index-1][0] if index else None)


def overlap(rows, regular, control, parents):
    result = {}
    for j,arm in enumerate(ARMS):
        candidate = coexistence(rows,j)
        at_grid = coexistence(regular,j)
        matched = coexistence(control,j)
        daughters = coexistence(rows,j,daughters_only=True)
        active = []
        births_during_first_unit = 0
        if candidate is not None:
            t = candidate['first']
            active = [a for a,due,birth in parents if due<=t<birth]
            births_during_first_unit = sum(t<birth<=t+1 for _,_,birth in parents)
        result[arm] = dict(onset=candidate,regular_onset=at_grid,control_onset=matched,
                          daughters_coexistence=daughters,active_cytokinesis=active,
                          abscissions_in_next_unit=births_during_first_unit,
                          primary_overlap=bool(active and births_during_first_unit))
    return result


def assess_families(data, reference, end, control):
    out = {}
    lookup = {a:j for j,a in enumerate(control['addresses'])}
    control_labels = scoring.labels(np.asarray(control['concentrations']))
    for j,arm in enumerate(ARMS):
        out[arm] = {}
        for origin,name in ((1,'N'),(-1,'G'),(0,'intermediate')):
            found = [(a,r) for a,r in data.items() if r['mother'][j]==origin]
            if origin:
                retained = [a for a,r in found if np.all(r['daughters'][:,j]==origin)]
                continuous = [a for a,_ in found if np.isnan(
                    reference['first_exit'][[int(a+'0',2),int(a+'1',2)],j]).all()]
                out[arm][name] = dict(mothers=len(found),retained_milestones=len(retained),
                    retained_continuously=len(continuous),failed_milestones=sorted(
                        a for a,_ in found if a not in retained),failed_continuous=sorted(
                        a for a,_ in found if a not in continuous))
                continue
            pairs = [r['daughters'][-1,j] for _,r in found]
            final_counts = dict(both_N=0,both_G=0,opposite=0,one_intermediate=0,both_intermediate=0)
            keys = {0:'opposite',2:'both_N',-2:'both_G',1:'one_intermediate',-1:'one_intermediate'}
            for a,b in pairs:
                key = keys[a+b] if a or b else 'both_intermediate'
                final_counts[key] += 1
            out[arm][name] = dict(mothers=len(found),final_pairs=final_counts)
        final_labels = scoring.labels(np.asarray(end['concentrations']))[j]
        live = dict(zip(end['addresses'],final_labels,strict=True))
        matches = [a for a in data if live[a+'0']==live[a+'1']==control_labels[j,lookup[a]]]
        out[arm]['same_age_control'] = dict(matches=len(matches),different=sorted(set(data)-set(matches)))
    return out


def daughter_stability(rows,families,end):
    """Count daughters that have held a terminal resolved profile for one unit."""
    states = {a:[] for a in end['addresses']}
    births = {a+tag:r for a,r in families.items() for tag in '01'}
    for a in states:
        states[a].append((births[a]['time'],births[a]['daughters'][0,:,int(a[-1])]))
    for row in rows:
        labels = scoring.labels(np.asarray(row['concentrations']))
        for j,address in enumerate(row['addresses']):
            if address in states:
                states[address].append((row['time'],labels[:,j]))
    result = {arm:dict(N=0,G=0) for arm in ARMS}
    for trace in states.values():
        for j,arm in enumerate(ARMS):
            final = trace[-1][1][j]
            if final==0:
                continue
            first = len(trace)-1
            while first and trace[first-1][1][j]==final:
                first -= 1
            if end['time']-trace[first][0]>=1:
                result[arm]['N' if final==1 else 'G'] += 1
    return result


def evaluate(seed):
    folder = study.ROOT/f'h{seed}'
    done = E.R.read(folder/'complete.json')
    if done['births']!=63 or abs(done['time']-study.END)>1e-10:
        raise ValueError('Incomplete early developmental history')
    rows = [E.R.read(p) for p in sorted((folder/'observations').glob('*.json'))]
    events,mechanics,lineage = [E.R.read(folder/name) for name in
                                ('events.json','mechanical-events.json','lineage.json')]
    entry = E.R.read(folder/'matched-entry.json')
    parents = [(m['parent_address'],lineage[m['parent']]['division_start'],m['time']) for m in mechanics[31:]]
    if len(parents)!=32 or any(not a<=b for _,a,b in parents):
        raise ValueError('Incomplete division timing')
    original = study.original.ROOT/f'h{seed}'/'observations'
    every = round(study.original.SAMPLE/study.original.DT)
    grid = range(round(study.ENTRY/study.original.DT),round(study.END/study.original.DT)+1,every)
    control = [E.R.read(original/f'{i:06d}.json') for i in grid]
    regular = {round(row['time']/study.original.DT):row for row in rows}
    waves = overlap(rows,[regular[i] for i in grid],control,parents)
    chemistry = E.chemistry()
    families = scoring.online_families(rows,events,mechanics,chemistry)
    refs = [scoring.replay(folder,rows,events,mechanics,chemistry,families,dt) for dt in (.001875,.0009375)]
    according = [assess_families(families,r,rows[-1],control[-1]) for r in refs]
    end = scoring.labels(np.asarray(rows[-1]['concentrations']))
    for r in refs:
        r['first_exit'] = [[None if np.isnan(x) else float(x) for x in row] for row in r['first_exit']]
    result = dict(history=seed,entry=entry,wave=dict(first_birth=parents[0][-1],last_birth=parents[-1][-1]),
                  formation=waves,final_counts={arm:scoring.counts(end[j]) for j,arm in enumerate(ARMS)},
                  stable_final_daughters=daughter_stability(rows,families,rows[-1]),inheritance=according[1],
                  families=families,references=refs,chemistry_steps_agree=bool(according[0]==according[1]))
    E.write_json(folder/'assessment.json',result)
    print(seed,'overlap',{a:r['primary_overlap'] for a,r in waves.items()},
          'first and last',parents[0][-1],parents[-1][-1],result['final_counts'],flush=True)
    return result


def main():
    study.ROOT.mkdir(exist_ok=True)
    E.write_json(study.ROOT/'registration.json',dict(protocol_sha256=E.sha(study.PROTOCOL),
                 histories=study.original.HISTORIES,entry=study.ENTRY,end=study.END,
                 scoring_sha256=E.sha(Path(__file__))))
    with ProcessPoolExecutor(max_workers=3) as pool:
        pending,active,results = set(study.original.HISTORIES),{},{}
        while pending or active:
            for seed in sorted(pending):
                folder = study.ROOT/f'h{seed}'
                if (folder/'complete.json').exists():
                    active[seed] = pool.submit(evaluate,seed)
                elif (folder/'failure.json').exists():
                    raise RuntimeError(f'Early wave failed in history {seed}')
            pending.difference_update(active)
            for seed,future in list(active.items()):
                if future.done():
                    results[str(seed)] = future.result()
                    del active[seed]
            if pending or active:
                time.sleep(30)
    E.write_json(study.ROOT/'comparison.json',dict(histories=results,protocol_sha256=E.sha(study.PROTOCOL)))


if __name__=='__main__':
    main()
