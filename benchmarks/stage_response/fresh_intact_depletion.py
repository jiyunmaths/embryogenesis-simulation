"""Test early ligand prediction of daughter recruitment after intact depletion."""
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations, product, repeat
from pathlib import Path

import numpy as np

from . import fresh_intact_intermediate_cue as intact
from . import fresh_lineage_compensation as base


E, source, formation = intact.E, intact.source, intact.formation
OUT = intact.OUT.with_name('fresh-intact-depletion-v1')
PROTOCOL = E.REPO/'docs/fresh_intact_depletion_protocol.md'
CUES = ('3e-05_favor0', '3e-05_favor1')
WINDOW = .30


def reference(history, dt, *, ligand=False):
    solver = base.Replay(history, dt)
    folder = source.ROOT/f'h{history}'
    first = E.R.read(folder/'observations'/'000000.json')
    c = solver.c
    v = np.asarray(first['volumes'])
    y = (np.asarray(first['concentrations'])[0]*np.stack((v,v,c['eta']*v)))[..., None]
    q,u = c['eta']*v,(1-c['theta'])*c['eta']*v
    event = solver.events[0]
    with np.load(folder/'native-geometry.npz') as archive:
        geom = E.R.REF.Geometry(archive,0)
        for left, right in zip(geom.t[:-1],geom.t[1:],strict=True):
            va,ga = geom.sample(left)
            vb,gb = geom.sample(right)
            formation.advance(y,va,vb,ga,gb,q,u,c,None,right-left,dt)
    if geom.t[-1]!=event['time'] or geom.ids!=event['ids_before']:
        raise ValueError('Unexpected first cleavage')
    y = np.ascontiguousarray((np.asarray(event['transfer'])@y).repeat(2,axis=-1))
    amount = 3.e-5*y[0,:,0].mean()
    for j, k in enumerate(event['ids_after']):
        y[0,j] += (1 if solver.names[k]=='0' else -1)*amount*np.array([1.,-1.])

    snapshots, traces = {}, {}

    def record(t,state,volumes,graph,addresses):
        snapshots[round(t/source.DT)] = dict(time=float(t),amounts=state.copy(),volumes=volumes.copy(),
            conductance=graph.copy(),addresses=addresses.copy(),labels=formation.marker_labels(state,volumes,c))

    def step(left,right,addresses,*args):
        if len(addresses)!=32 or left>=source.STAGE+WINDOW:
            return formation.advance(*args)
        samples = []

        def observe(f,fm):
            samples.append(fm.copy())

        budget = formation.advance(*args,ligand_observer=observe)
        traces[(left,right)] = (addresses,np.stack(samples))
        return budget

    sham = solver.run(event['time'],y,observer=record,stepper=step if ligand else None)
    published = E.R.read(intact.OUT/f'h{history}-{dt:g}.json')['anchors']
    end = round(source.STAGE/source.DT)
    for i,cue in enumerate(CUES):
        for name, labels in [('24.0',dict(zip(snapshots[end]['addresses'],snapshots[end]['labels'][i],strict=True))),
                             ('31.5',{a:x[i] for a,x in sham['labels'].items()})]:
            if labels != published[name]['arms'][cue]['labels']:
                raise ValueError(f'Archived intact label mismatch at {name}')
    return solver,snapshots,sham,traces


def select(history, *, prepare=reference):
    coarse, fine = (prepare(history,dt)[1] for dt in formation.STEPS)
    rows = []
    for i, bit, arm in product(range(2), ('0','1'), base.CLASSES):
        row = dict(cue=CUES[i],lineage=bit,arm=arm)
        target = base.CLASSES[arm]
        for tick, sample in sorted(fine.items()):
            addresses = sample['addresses']
            slots = [j for j,a in enumerate(addresses) if a[0]==bit]
            marks = sample['labels'][i]
            pool = [j for j in slots if marks[j]==target]
            intermediate = sorted(addresses[j] for j in slots if marks[j]==0)
            if len(pool)<2 or not intermediate or not np.any(marks[slots]==-target):
                continue
            np.testing.assert_array_equal(addresses,coarse[tick]['addresses'])
            if not np.array_equal(marks[slots],coarse[tick]['labels'][i,slots]):
                continue
            logv = np.log(sample['volumes'])
            logg = np.log(sample['conductance'].sum(1))
            j,k = min(combinations(sorted(pool,key=addresses.__getitem__),2),key=lambda pair:(
                abs(logv[pair[0]]-logv[pair[1]])+abs(logg[pair[0]]-logg[pair[1]]),
                addresses[pair[0]],addresses[pair[1]]))
            row.update(tick=tick,time=sample['time'],targets=[addresses[j],addresses[k]],intermediate=intermediate)
            break
        rows.append(row)
    return history,rows


def run(case,selections, *, prepare=reference,destination=OUT):
    history,dt = case
    solver,snapshots,sham,sham_trace = prepare(history,dt,ligand=True)
    thresholds = intact.Scoring(solver.events[31]['time'])
    results = []
    for row in selections[history]:
        if 'tick' not in row:
            continue
        i = CUES.index(row['cue'])
        arm = row['arm']
        target = base.CLASSES[arm]
        sample = snapshots[row['tick']]
        removed = tuple(row['targets'])
        kept = [j for j,a in enumerate(sample['addresses']) if a not in removed]
        mothers = row['intermediate']
        family_addresses = {a+b for a in mothers for b in ('0','1')}
        retention = dict.fromkeys(family_addresses,True)
        cumulative = np.zeros(len(mothers))
        duration = 0.
        end_early = row['time']+WINDOW

        def step(left,right,addresses,*args):
            nonlocal duration
            if left<end_early-1.e-12:
                if right>end_early+1.e-12:
                    raise ValueError('Early window must end on a geometry sample')
                sham_addresses, recorded = sham_trace[left,right]
                donor_slots = [sham_addresses.index(a) for a in mothers]
                slots = [addresses.index(a) for a in mothers]
                actual = []

                def observe(f,fm):
                    actual.append(fm[slots,0])

                budget = formation.advance(*args,ligand_observer=observe)
                cumulative[:] += (np.asarray(actual)-recorded[:,donor_slots,i]).mean(0)*(right-left)
                duration += right-left
                return budget
            active = [(j,a) for j,a in enumerate(addresses) if a in family_addresses]
            if not active:
                return formation.advance(*args)
            slots, names = zip(*active,strict=True)
            slots = list(slots)

            def record(state,v,t):
                for a, mark in zip(names,thresholds.classify(state[:,slots],v[slots])[:,0],strict=True):
                    retention[a] &= int(mark)==target

            record(args[0],args[1],left)
            return formation.advance(*args,dose_observer=record,start_time=left)

        trajectory = solver.run(sample['time'],sample['amounts'][:,kept,i:i+1],removed,stepper=step)
        if abs(duration-WINDOW)>1.e-11:
            raise ValueError('Incomplete early ligand window')
        score = base.outcome(trajectory,sham,arm,dict(row,removed={arm:removed}),i)
        candidates = []
        for j,a in enumerate(mothers):
            family = score['resolved_intermediate_families'][a]
            at_risk = family['expected_end']!=[target,target]
            persists = family['birth']==family['end']==[target,target] and all(retention[a+b] for b in ('0','1'))
            slot = sample['addresses'].index(a)
            n,g = sample['amounts'][:2,slot,i]/sample['volumes'][slot]
            candidates.append(dict(mother=a,**family,at_risk=at_risk,recruited=bool(at_risk and persists),
                mean_ligand_delta=cumulative[j]/duration,ligand_score=-target*cumulative[j]/duration,
                marker_score=-target*np.log(g/n),starting_N=n,starting_G=g))
        results.append(dict(row,candidates=candidates,score=score))
    output = dict(history=history,dt=dt,rows=results,sham_budget=sham['budget'])
    E.write_json(destination/f'h{history}-{dt:g}.json',output)
    print(history,dt,len(results),'eligible',sum(x['recruited'] for r in results for x in r['candidates']),
          'recruited mothers',flush=True)
    return output


def discrimination(groups):
    fields = ('ligand_score','marker_score')
    ranks = {k:[] for k in fields}
    for group in groups:
        yes = [x for x in group if x['recruited']]
        no = [x for x in group if not x['recruited']]
        for a,b in product(yes,no):
            for field in fields:
                d = a[field]-b[field]
                ranks[field].append(.5 if abs(d)<1.e-12 else float(d>0))
    return dict(comparable_pairs=len(ranks[fields[0]]),
                **{k:float(np.mean(v)) if v else None for k,v in ranks.items()})


def summarize(runs):
    rows = [r for run0 in runs for r in run0['rows']]
    output = {}
    for label, eligible in [('all_intermediates',False),('at_risk',True)]:
        stats = {}
        for arm in ('all', *base.CLASSES):
            groups = [[x for x in row['candidates'] if not eligible or x['at_risk']]
                      for row in rows if arm=='all' or row['arm']==arm]
            combined = [x for g in groups for x in g]
            stats[arm] = dict(mothers=len(combined),recruited=sum(x['recruited'] for x in combined),
                              pooled=discrimination([combined]),within_intervention=discrimination(groups))
        output[label] = stats
    return output


def main():
    OUT.mkdir(exist_ok=True)
    cases = list(product(source.HISTORIES,formation.STEPS))
    inputs = [intact.OUT/'comparison.json',intact.OUT/'registration.json',Path(base.__file__),
              Path(formation.advance.__code__.co_filename)]
    inputs.extend(intact.OUT/f'h{h}-{dt:g}.json' for h,dt in cases)
    E.write_json(OUT/'registration.json',dict(cases=cases,cues=CUES,window=WINDOW,
        protocol_sha256=E.sha(PROTOCOL),code_sha256=E.sha(Path(__file__)),inputs={str(p):E.sha(p) for p in inputs}))
    with ProcessPoolExecutor(max_workers=len(cases)) as pool:
        selections = dict(pool.map(select,source.HISTORIES))
        E.write_json(OUT/'selection.json',{str(h):v for h,v in selections.items()})
        print(sum('tick' in r for rows in selections.values() for r in rows),'eligible of 24',flush=True)
        results = list(pool.map(run,cases,repeat(selections)))
    differences = []
    max_ligand_delta = 0.
    for coarse,fine in zip(results[::2],results[1::2],strict=True):
        for a,b in zip(coarse['rows'],fine['rows'],strict=True):
            for x,y in zip(a['candidates'],b['candidates'],strict=True):
                if any(x[k]!=y[k] for k in ('birth','end','expected_end','recruited')):
                    differences.append([fine['history'],b['cue'],b['lineage'],b['arm'],y['mother']])
                max_ligand_delta = max(max_ligand_delta,abs(x['mean_ligand_delta']-y['mean_ligand_delta']))
    E.write_json(OUT/'comparison.json',dict(histories=results[1::2],prediction=summarize(results[1::2]),
        coarse_prediction=summarize(results[::2]),timestep_differences=differences,max_ligand_delta=max_ligand_delta))


if __name__=='__main__':
    main()
