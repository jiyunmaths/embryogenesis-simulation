"""Test composition repair by selectively removing a resolved early cell."""
from concurrent.futures import ProcessPoolExecutor
from itertools import product, repeat
from pathlib import Path

import numpy as np

from . import fresh_lineage_reconnection_timing as timing


E, source = timing.E, timing.source
formation = timing.isolation.formation
OUT = timing.OUT.with_name('fresh-lineage-compensation-v1')
PROTOCOL = E.REPO/'docs/fresh_lineage_compensation_protocol.md'
CLASSES = {'N_high': 1, 'G_high': -1}


class Replay:
    def __init__(self, seed, dt, *, folder=None, stage=source.STAGE, end=source.END):
        self.seed,self.dt = seed,dt
        self.stage,self.end = stage,end
        folder = source.ROOT/f'h{seed}' if folder is None else folder
        self.events,self.mechanics = [E.R.read(folder/k) for k in ('events.json','mechanical-events.json')]
        self.names = {cell:a for m in self.mechanics for cell,a in
                      zip(m['children'],m['child_addresses'],strict=True)}
        self.c = E.chemistry()
        with np.load(folder/'native-geometry.npz') as archive:
            self.geometry = [E.R.REF.Geometry(archive,i) for i in range(1,64)]

    def run(self, start, initial, removed=None, observer=None, *, stepper=None):
        removed_prefixes = () if removed is None else (removed,) if isinstance(removed, str) else tuple(removed)
        y = np.ascontiguousarray(initial.copy())
        initial_ligand = y[2].sum(0)
        budget = np.zeros(y.shape[-1])
        max_budget = 0.
        births = {}
        for i,geom in enumerate(self.geometry,1):
            if geom.t[-1]<=start:
                continue
            left = max(start,float(geom.t[0]))
            addresses = [self.names[cell] for cell in geom.ids]
            slots = [j for j,a in enumerate(addresses) if not a.startswith(removed_prefixes)]
            addresses = [addresses[j] for j in slots]
            edges = np.ix_(slots,slots)
            v,g = geom.sample(left)
            v,g = v[slots],g[edges]
            q,u = (np.asarray(self.events[i-1][k])[slots] for k in ('q_after','u_after'))
            if y.shape[1]!=len(addresses):
                raise ValueError('State does not match the surviving geometry')
            if i>=32 and left==geom.t[0]:
                birth = self.mechanics[i-1]
                if not birth['parent_address'].startswith(removed_prefixes):
                    marks = formation.marker_labels(y,v,self.c)
                    births[birth['parent_address']] = {a:marks[:,addresses.index(a)] for a in birth['child_addresses']}
            knots = geom.t[geom.t>left]
            if self.end < geom.t[-1]:
                knots = np.r_[knots[knots<self.end],self.end]
            for t in knots:
                v1,g1 = geom.sample(t)
                v1,g1 = v1[slots],g1[edges]
                args = (y,v,v1,g,g1,q,u,self.c,None,t-left,self.dt)
                budget += formation.advance(*args) if stepper is None else stepper(left,t,addresses,*args)
                max_budget = max(max_budget,float(abs(y[2].sum(0)-initial_ligand-budget).max()))
                left,v,g = float(t),v1,g1
                if observer is not None and i==31 and t<=self.stage and round(t/source.DT)%timing.COARSE==0:
                    observer(t,y,v,g,addresses)
            if i==63:
                break
            event = self.events[i]
            if event['ids_before']!=geom.ids or event['time']!=left:
                raise ValueError('Unexpected source birth or cell order')
            kept = [j for j,k in enumerate(event['ids_after']) if not self.names[k].startswith(removed_prefixes)]
            transfer = np.asarray(event['transfer'])[np.ix_(kept,slots)]
            np.testing.assert_allclose(transfer.sum(0),1.,atol=1e-12,rtol=0.)
            np.testing.assert_allclose(transfer@q,np.asarray(event['q_after'])[kept],atol=1e-12,rtol=0.)
            np.testing.assert_allclose(transfer@u,np.asarray(event['u_after'])[kept],atol=1e-12,rtol=0.)
            y = np.ascontiguousarray(transfer@y)
        if (left!=self.end or len(addresses)!=64-2*len(removed_prefixes)
                or not np.isfinite(y).all() or y.min()<=0. or max_budget>=1e-8):
            raise ValueError('Incomplete or nonconservative compensation replay')
        return dict(labels=dict(zip(addresses,formation.marker_labels(y,v,self.c).T,strict=True)),
                    budget=max_budget,births=births)


def reference(seed,dt,tick):
    case = Replay(seed,dt)
    entry, _ = timing.load_capture((seed,dt))[tick]
    snapshots = {}

    def record(t,y,v,g,addresses):
        key = round(t/source.DT)
        snapshots[key] = dict(time=float(t),amounts=y.copy(),volumes=v.copy(),
                              conductance=g.copy(),addresses=addresses.copy(),
                              labels=formation.marker_labels(y,v,case.c))

    sham = case.run(tick*source.DT,entry,observer=record)
    timepoint = E.R.read(timing.OUT/f'h{seed}-{dt:g}-fine.json')
    known = [row for row in timepoint['rows'] if row['tick']==tick]
    if len(known)!=2:
        raise ValueError('Missing source endpoint for the early reconnection')
    for i,row in enumerate(known):
        for bit in ('0','1'):
            label = np.array([v[i] for a,v in sham['labels'].items() if a[0]==bit])
            if formation.counts(label)!=row['endpoint_lineages'][bit]:
                raise ValueError('Unmodified compensation start changed the reconnected endpoint')
    return case,snapshots,sham


def select(seed,tick):
    _,snapshots,_ = reference(seed,timing.STEPS[-1],tick)
    plan = []
    for i,cue in enumerate(timing.CUES):
        for bit in ('0','1'):
            for clock,sample in snapshots.items():
                addresses = sample['addresses']
                marks = sample['labels'][i]
                slots = [j for j,a in enumerate(addresses) if a[0]==bit]
                pools = {k:[j for j in slots if marks[j]==value] for k,value in CLASSES.items()}
                intermediate = [addresses[j] for j in slots if marks[j]==0]
                if not intermediate or not all(pools.values()):
                    continue
                volumes,degree = sample['volumes'],sample['conductance'].sum(axis=1)
                n,g = min(product(*pools.values()),key=lambda pair:(
                    abs(np.log(volumes[pair[0]]/volumes[pair[1]]))+
                    abs(np.log(degree[pair[0]]/degree[pair[1]])),
                    addresses[pair[0]], addresses[pair[1]]))
                plan.append(dict(cue=cue,lineage=bit,tick=clock,intermediate=sorted(intermediate),
                                 removed={'N_high':addresses[n],'G_high':addresses[g]},
                                 removed_volumes=[volumes[n],volumes[g]],
                                 removed_conductance=[degree[n],degree[g]]))
                break
    return seed,plan


def outcome(run,sham,arm,chosen,i):
    bit = chosen['lineage']
    removed = chosen['removed'][arm]
    removed_prefixes = (removed,) if isinstance(removed, str) else tuple(removed)
    target = CLASSES[arm]
    initial = {a:v[i] for a,v in sham['labels'].items() if a[0]==bit}
    survivors = {a:int(v[0]) for a,v in run['labels'].items() if a[0]==bit}
    deletion = {a:x for a,x in initial.items() if not a.startswith(removed_prefixes)}
    if survivors.keys()!=deletion.keys():
        raise ValueError('A survivor does not match the sham lineage')
    sham_count,expected,actual = [sum(v==target for v in y.values()) for y in (initial,deletion,survivors)]
    baseline,deleted,observed = [count/len(y) for count,y in
                                 zip((sham_count,expected,actual),(initial,deletion,survivors),strict=True)]
    difference = abs(baseline-deleted)-abs(baseline-observed)
    recruited = [a for a,v in survivors.items() if v==target and deletion[a]!=target]
    lost = [a for a,v in deletion.items() if v==target and survivors[a]!=target]
    intermediates = set(chosen['intermediate'])
    return dict(
        deleted_address=removed,sham_counts=formation.counts(np.array(list(initial.values()))),
        deletion_only_counts=formation.counts(np.array(list(deletion.values()))),
        observed_counts=formation.counts(np.array(list(survivors.values()))),
        shares=dict(sham=baseline,deletion_only=deleted,observed=observed),
        net_extra_daughters=actual-expected,recruited=recruited,lost=lost,
        recruited_from_intermediate=[a for a in recruited if a[:-1] in intermediates],
        lost_from_intermediate=[a for a in lost if a[:-1] in intermediates],
        deviation_reduction=difference,proportion_moved_closer=difference>1e-12,
        restored_within_one_daughter=bool(actual>expected and abs(observed-baseline)<=1/len(survivors)+1e-12),
        resolved_intermediate_families={a:dict(
            birth=[int(run['births'][a][a+suffix][0]) for suffix in ('0','1')],
            end=[survivors[a+suffix] for suffix in ('0','1')],
            expected_end=[int(deletion[a+suffix]) for suffix in ('0','1')])
            for a in sorted(intermediates)},budget=run['budget'])


def run(case,tick,selections):
    seed,dt = case
    solver,snapshots,sham = reference(seed,dt,tick)
    rows = []
    for chosen in selections[seed]:
        sample = snapshots[chosen['tick']]
        i = timing.CUES.index(chosen['cue'])
        addresses = sample['addresses']
        measured = dict(zip(addresses,sample['labels'][i],strict=True))
        if (any(measured[a]!=CLASSES[name] for name,a in chosen['removed'].items())
                or any(measured[a]!=0 for a in chosen['intermediate'])):
            raise ValueError('The selected intervention state changed with the chemistry step')
        arms = {}
        for arm,removed in chosen['removed'].items():
            kept = [j for j,a in enumerate(addresses) if a!=removed]
            trajectory = solver.run(sample['time'],sample['amounts'][:,kept,i:i+1],removed)
            arms[arm] = outcome(trajectory,sham,arm,chosen,i)
        rows.append(dict(**chosen,arms=arms))
    result = dict(history=seed,dt=dt,rows=rows,sham_ligand_budget=sham['budget'])
    E.write_json(OUT/f'h{seed}-{dt:g}.json',result)
    print(seed,dt,len(rows),'matched lineage contexts',flush=True)
    return result


def main():
    OUT.mkdir(exist_ok=True)
    reference_file = timing.OUT/'comparison.json'
    tick = E.R.read(reference_file)['earliest_tick']
    cases = list(product(source.HISTORIES,timing.STEPS))
    inputs = [reference_file,timing.OUT/'registration.json']
    inputs.extend(timing.OUT/f'h{h}-{dt:g}-{kind}' for h,dt in cases for kind in ('fine.json','inputs.npz'))
    E.write_json(OUT/'registration.json',dict(cases=cases,reconnection_tick=tick,removal_count=1,
        protocol_sha256=E.sha(PROTOCOL),code_sha256=E.sha(Path(__file__)),
        inputs={str(p):E.sha(p) for p in inputs}))
    with ProcessPoolExecutor(max_workers=len(cases)) as pool:
        selections = dict(pool.map(select,source.HISTORIES,repeat(tick)))
        E.write_json(OUT/'selection.json',{str(k):v for k,v in selections.items()})
        runs = list(pool.map(run,cases,repeat(tick),repeat(selections)))
    histories = {}
    for coarse,fine in zip(runs[::2],runs[1::2],strict=True):
        differences = []
        for a,b in zip(coarse['rows'],fine['rows'],strict=True):
            for arm,out in b['arms'].items():
                if any(out[k]!=a['arms'][arm][k] for k in ('observed_counts','recruited','lost')):
                    differences.append([b['cue'],b['lineage'],arm])
        histories[str(fine['history'])] = dict(**fine,timestep_disagreements=differences)
    E.write_json(OUT/'comparison.json',dict(histories=histories))


if __name__=='__main__':
    main()
