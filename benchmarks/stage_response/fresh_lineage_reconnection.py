"""Restore cross-lineage exchange after both lineages form a profile mixture."""
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
from types import FunctionType

import numpy as np

from . import fresh_lineage_isolation as isolation


E, source = isolation.E, isolation.source
formation = isolation.formation
OUT = isolation.OUT.with_name('fresh-lineage-reconnection-v1')
PROTOCOL = E.REPO/'docs/fresh_lineage_reconnection_protocol.md'


def recover_entry(case):
    entry = {}

    class Capture(isolation.LineageReadouts):
        def record(self,branches,volumes,addresses,groups,time,anchor=None):
            super().record(branches,volumes,addresses,groups,time,anchor)
            if anchor=='t24':
                entry.update(amounts=branches['lineage_blocked'].copy(),volumes=volumes.copy(),
                             addresses=addresses.copy())

    run = isolation.run
    rebuild = FunctionType(run.__code__,dict(run.__globals__,LineageReadouts=Capture,OUT=OUT/'entry-checks'))
    recreated = rebuild(case)
    seed,dt = case
    prior = E.R.read(isolation.OUT/f'h{seed}-{dt:g}.json')
    if E.R.read(OUT/'entry-checks'/f'h{seed}-{dt:g}.json')['anchors']!=prior['anchors'] or not entry:
        raise ValueError('The pre-reconnection replay changed archived labels')
    if recreated['anchors']['t24']['time']!=source.STAGE:
        raise ValueError('The entry snapshot is mistimed')
    return entry,prior


class Mixture:
    def __init__(self):
        self.limits = isolation.LineageReadouts()
        self.first_unmixed = np.full((2,2),np.inf)
        self.minimum = np.full((2,2,2),64)
        self.observations = 0

    def observe_epoch(self,addresses):
        groups = [np.array([a[0]==b for a in addresses]) for b in ('0','1')]

        def observe(y,v,time):
            n,g = y[:2]/v[:,None]
            mark = np.where((n>self.limits.hi)&(g<self.limits.gstar),1,
                           np.where((n<self.limits.lo)&(g>self.limits.gstar),-1,0))
            for bit,group in enumerate(groups):
                counts = np.stack([np.sum(mark[group]==k,axis=0) for k in (1,-1)],axis=1)
                self.minimum[bit] = np.minimum(self.minimum[bit],counts)
                failure = (counts==0).any(axis=1)
                self.first_unmixed[bit] = np.where(failure,
                                                   np.minimum(self.first_unmixed[bit],time),
                                                   self.first_unmixed[bit])
            self.observations += 1
            return mark
        return observe


def run(case):
    seed,dt = case
    entry,prior = recover_entry(case)
    folder = source.ROOT/f'h{seed}'
    events,mech = [E.R.read(folder/k) for k in ('events.json','mechanical-events.json')]
    c = E.chemistry()
    y = entry['amounts'].copy()
    initial = y[2].sum(0)
    q,u = (np.asarray(events[30][key]) for key in ('q_after','u_after'))
    lookup = dict(zip(events[30]['ids_after'],entry['addresses'],strict=True))
    budget = np.zeros(2)
    max_budget = 0.
    tracker = Mixture()
    families = {}
    with np.load(folder/'native-geometry.npz') as data:
        for i in range(31,64):
            geom = E.R.REF.Geometry(data,i)
            addresses = [lookup[cell] for cell in geom.ids]
            left = source.STAGE if i==31 else float(geom.t[0])
            va,ga = geom.sample(left)
            score = tracker.observe_epoch(addresses)
            first = score(y,va,left)
            if i==31:
                if addresses!=entry['addresses'] or not np.array_equal(va,entry['volumes']):
                    raise ValueError('Reconnection changes geometry at entry')
                for j,cue in enumerate(isolation.CUES):
                    if dict(zip(addresses,first[:,j],strict=True))!=prior['anchors']['t24']['lineage_blocked'][cue]['labels']:
                        raise ValueError('Reconnection changes entry labels')
            else:
                parent = mech[i-1]['parent_address']
                child = [addresses.index(a) for a in mech[i-1]['child_addresses']]
                families[parent]['daughters_at_birth'] = first[child]
            for right in geom.t[geom.t>left]:
                vb,gb = geom.sample(right)
                budget += formation.advance(y,va,vb,ga,gb,q,u,c,None,right-left,dt,
                                             dose_observer=score,start_time=left)
                max_budget = max(max_budget,float(abs(y[2].sum(0)-initial-budget).max()))
                left,va,ga = float(right),vb,gb
            terminal = score(y,va,left)
            if i==63:
                break
            e,m = events[i],mech[i]
            if e['time']!=left or e['ids_before']!=geom.ids:
                raise ValueError('Source division mismatch')
            parent = m['parent_address']
            families[parent] = dict(birth_time=left,
                                    mother_before_birth=terminal[addresses.index(parent)])
            transfer = np.asarray(e['transfer'])
            np.testing.assert_allclose(transfer.sum(0),1.,atol=1e-12,rtol=0.)
            q,u = transfer@q,transfer@u
            np.testing.assert_allclose(q,e['q_after'],atol=1e-12,rtol=0.)
            np.testing.assert_allclose(u,e['u_after'],atol=1e-12,rtol=0.)
            y = np.ascontiguousarray(transfer@y)
            lookup.update(zip(m['children'],m['child_addresses'],strict=True))
    if (left!=source.END or len(families)!=32 or max_budget>=1e-8
            or not np.isfinite(y).all() or y.min()<=0):
        raise ValueError('Incomplete or invalid reconnection replay')
    outcomes = {}
    for j,cue in enumerate(isolation.CUES):
        row = terminal[:,j]
        labels = dict(zip(addresses,row,strict=True))
        original = prior['anchors']['t24']['lineage_blocked'][cue]['labels']
        controls = prior['anchors']['t31.5']
        by_family = {}
        for a,f in families.items():
            expected = original[a]
            at_birth = f['daughters_at_birth'][:,j]
            end = [labels[a+b] for b in ('0','1')]
            by_family[a] = dict(t24=expected,mother_before_birth=f['mother_before_birth'][j],
                                daughters_at_birth=at_birth,daughters_at_end=end,
                                birth_time=f['birth_time'],matched=bool(expected and
                                 f['mother_before_birth'][j]==expected and np.all(at_birth==expected)
                                 and end==[expected]*2))
        outcomes[cue] = dict(
            labels=labels,
            lineages={str(bit):formation.counts(row[[a[0]==str(bit) for a in addresses]])
                      for bit in range(2)},
            first_unmixed=[None if np.isinf(t) else float(t) for t in tracker.first_unmixed[:,j]],
            minimum_NG_count=tracker.minimum[:,j],
            label_changes_from_blocked=sum(v!=controls['lineage_blocked'][cue]['labels'][a] for a,v in labels.items()),
            label_changes_from_intact=sum(v!=controls['intact'][cue]['labels'][a] for a,v in labels.items()),
            families=by_family)
    out = dict(history=seed,dt=dt,entry=source.STAGE,end=left,
               budget_error=max_budget,observations=tracker.observations,outcomes=outcomes)
    E.write_json(OUT/f'h{seed}-{dt:g}.json',out)
    print(seed,dt,{c: (x['lineages'],x['first_unmixed'],x['label_changes_from_blocked'])
                    for c,x in outcomes.items()},flush=True)
    return out


def main():
    OUT.mkdir(exist_ok=True)
    (OUT/'entry-checks').mkdir(exist_ok=True)
    cases = list(product(source.HISTORIES,formation.STEPS))
    inputs = [isolation.OUT/'registration.json',isolation.OUT/'comparison.json']
    inputs.extend(isolation.OUT/f'h{h}-{dt:g}.json' for h,dt in cases)
    E.write_json(OUT/'registration.json',dict(cases=cases,arms=isolation.CUES,
        protocol_sha256=E.sha(PROTOCOL),code_sha256=E.sha(Path(__file__)),
        isolation_code_sha256=E.sha(Path(isolation.__file__)),
        inputs={str(p):E.sha(p) for p in inputs}))
    with ProcessPoolExecutor(max_workers=len(cases)) as pool:
        results = list(pool.map(run,cases))
    histories = {}
    for a,b in zip(results[::2],results[1::2],strict=True):
        checks = {cue:dict(
            labels=sum(v!=a['outcomes'][cue]['labels'][k] for k,v in x['labels'].items()),
            same_mixture=(x['first_unmixed']==[None,None])==(a['outcomes'][cue]['first_unmixed']==[None,None]))
                  for cue,x in b['outcomes'].items()}
        histories[str(b['history'])] = dict(**b,timestep_agreement=checks)
    E.write_json(OUT/'comparison.json',dict(histories=histories))


if __name__=='__main__':
    main()
