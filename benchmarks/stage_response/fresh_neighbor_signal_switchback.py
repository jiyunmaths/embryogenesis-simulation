"""Return neighbor-redirected developing cells to their native tissue."""
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
from types import FunctionType

import numpy as np

from . import fresh_neighbor_signal_formation as formation


E, source = formation.E, formation.source
OUT = formation.OUT.with_name('fresh-neighbor-signal-switchback-v1')
PROTOCOL = E.REPO/'docs/fresh_neighbor_signal_switchback_protocol.md'
ENTRY, END = formation.END, source.END
MODES = ('crossed_full_state', 'native_local_ligand')


def rebuild(case):
    """Capture the exact start from the unchanged, registered formation replay."""
    result = {}

    def capture(arrays, volumes, chemistry, addresses):
        result.update(native=arrays['native'].copy(), crossed=arrays['crossed_replay'].copy(),
                      volumes=volumes.copy(), addresses=addresses)
        return formation.scores(arrays, volumes, chemistry, addresses)

    fn = formation.run
    runner = FunctionType(fn.__code__, dict(fn.__globals__, scores=capture, OUT=OUT/'entry-checks'))
    actual = runner(case)
    seed, dt = case
    expected = E.R.read(formation.OUT/f'h{seed}-{dt:g}.json')
    for arm in ('native', 'crossed_replay'):
        if any(actual['arms'][arm][cue]['labels']!=expected['arms'][arm][cue]['labels']
               for cue in formation.CUES):
            raise ValueError('Rebuilt state disagrees with the registered formation outcomes')
    return result, expected['arms']


class FamilyScores:
    def __init__(self, targets):
        self.expected = np.array([target['switched'] for target in targets])[:, None]
        self.targets = targets
        self.first_loss = np.full((len(targets),3), np.inf)
        self.last = np.full((len(targets),3), 2)
        self.birth = self.last.copy()
        self.milestones = {age:self.last.copy() for age in (1,3)}
        self.birth_times = {}
        model = E.network(1)
        lo,hi = E.PRIMARY
        xm = model.alpha/(1+(2*model.K)**-4)
        self.lower, self.upper, self.g = lo*xm, hi*xm, model.uniform()[1]

    def route(self, addresses):
        live = {a:i for i,a in enumerate(addresses)}
        routes = []
        for j, target in enumerate(self.targets):
            address = target['address']
            lineage = (address,) if address in live else (address+'0', address+'1')
            routes.extend((j, 0 if len(a)==5 else int(a[-1])+1, live[a], target['column'],
                           self.birth_times.get(address, np.inf)) for a in lineage)
        target,member,slot,arm,birth = map(np.asarray,zip(*routes,strict=True))
        target,member,slot,arm = (array.astype(int) for array in (target,member,slot,arm))

        def score(amounts, volumes, time):
            n,g = amounts[:2,slot,arm]/volumes[slot]
            labels = np.where((n>self.upper)&(g<self.g),1,
                              np.where((n<self.lower)&(g>self.g),-1,0))
            pair = (target,member)
            loss = (labels!=self.expected[target,0]) & np.isinf(self.first_loss[pair])
            self.first_loss[pair] = np.where(loss,time,self.first_loss[pair])
            new = self.birth[pair]==2
            self.birth[pair] = np.where(new,labels,self.birth[pair])
            self.last[pair] = labels
            for age,table in self.milestones.items():
                due = (member>0)&(time>=birth+age-1e-10)&(table[pair]==2)
                table[pair] = np.where(due,labels,table[pair])
        return score

    def results(self):
        rows = []
        for j,target in enumerate(self.targets):
            expect = target['switched']
            if (self.birth[j,0]!=expect or np.any(self.birth[j]==2) or np.any(self.last[j]==2)
                    or any(np.any(x[j,1:]==2) for x in self.milestones.values())):
                raise ValueError(f'Missing state in {target}')
            first = [None if np.isinf(t) else float(t) for t in self.first_loss[j]]
            rows.append(dict(**target, birth_time=self.birth_times[target['address']],
                mother_at_t24=int(self.birth[j,0]), mother_before_birth=int(self.last[j,0]),
                daughters_at_birth=self.birth[j,1:], daughters_at_age1=self.milestones[1][j,1:],
                daughters_at_age3=self.milestones[3][j,1:], daughters_at_end=self.last[j,1:],
                first_exit=first, retained_continuously=all(t is None for t in first),
                both_daughters_end_switched=bool(np.all(self.last[j,1:]==expect)),
                both_daughters_end_native=bool(np.all(self.last[j,1:]==target['native']))))
        return rows


def run(case):
    seed,dt = case
    entry, parent = rebuild(case)
    c = E.chemistry()
    original = source.ROOT/f'h{seed}'
    events,mechanics = [E.R.read(original/name) for name in ('events.json','mechanical-events.json')]
    targets, columns = [], [entry['native'][:,:,i] for i in range(len(source.ARMS))]
    addresses = entry['addresses']
    for i,cue in enumerate(source.ARMS):
        for addr in sorted(parent['crossed_replay'][cue]['direct_reversals']):
            slot = addresses.index(addr)
            for mode in MODES:
                state = entry['native'][:,:,i].copy()
                nspecies = 3 if mode=='crossed_full_state' else 2
                state[:nspecies,slot] = entry['crossed'][:nspecies,slot,i]
                targets.append(dict(cue=cue,address=addr,mode=mode,column=len(columns),
                    native=parent['native'][cue]['labels'][addr],
                    switched=parent['crossed_replay'][cue]['labels'][addr]))
                columns.append(state)
    initial = np.stack(columns,axis=-1)
    y = initial.copy()
    start_ligand = y[2].sum(0)
    budget = np.zeros(y.shape[-1])
    tracker = FamilyScores(targets)
    q,u = (np.asarray(events[30][k]) for k in ('q_after','u_after'))
    lookup = dict(zip(events[30]['ids_after'],addresses,strict=True))
    max_budget = 0.
    with np.load(original/'native-geometry.npz') as archive:
        for i in range(31,64):
            geo = E.R.REF.Geometry(archive,i)
            left = ENTRY if i==31 else float(geo.t[0])
            addresses = [lookup[cell] for cell in geo.ids]
            va,ga = geo.sample(left)
            if i==31:
                if addresses!=entry['addresses'] or not np.array_equal(entry['volumes'],va):
                    raise ValueError('Rejoin geometry differs from the source entry')
            score = tracker.route(addresses)
            score(y,va,left)
            for right in geo.t[geo.t>left]:
                vb,gb = geo.sample(right)
                budget += formation.advance(y,va,vb,ga,gb,q,u,c,None,right-left,dt,
                                           dose_observer=score,start_time=left)
                max_budget = max(max_budget, float(abs(y[2].sum(0)-start_ligand-budget).max()))
                left,va,ga = float(right),vb,gb
            if i==63:
                break
            e,m = events[i],mechanics[i]
            if e['ids_before']!=geo.ids or e['time']!=left:
                raise ValueError('Invalid abscission clock')
            transfer = np.asarray(e['transfer'])
            np.testing.assert_allclose(transfer.sum(0),1.,atol=1e-12,rtol=0.)
            q,u = transfer@q,transfer@u
            np.testing.assert_allclose(q,e['q_after'],atol=1e-12,rtol=0.)
            np.testing.assert_allclose(u,e['u_after'],atol=1e-12,rtol=0.)
            y = np.ascontiguousarray(transfer@y)
            lookup.update(zip(m['children'],m['child_addresses'],strict=True))
            tracker.birth_times[m['parent_address']] = float(e['time'])
    if left!=END or max_budget>=1e-8 or not np.isfinite(y).all() or y.min()<=0:
        raise ValueError('Incomplete or invalid continuation')
    reference = E.R.read(original/'observations'/f'{round(END/source.DT):06d}.json')
    if addresses!=reference['addresses']:
        raise ValueError('Source endpoint address order changed')
    actual_labels = formation.marker_labels(y[:,:,:3],va,c)
    expected_labels = formation.labels(np.asarray(reference['concentrations']))
    if not np.array_equal(actual_labels,expected_labels):
        raise ValueError('Native continuation changes an archived terminal label')
    rows = tracker.results()
    for row in rows:
        cue = source.ARMS.index(row['cue'])
        row['native_daughter_profiles'] = [int(actual_labels[cue,addresses.index(row['address']+bit)])
                                           for bit in ('0','1')]
    out = dict(history=seed,dt=dt,entry=ENTRY,end=END,max_ligand_budget_error=max_budget,
               native_endpoint_label_disagreements=0,families=rows)
    np.savez_compressed(OUT/f'h{seed}-{dt:g}-entry.npz',initial=initial,
                        addresses=entry['addresses'], volumes=entry['volumes'])
    E.write_json(OUT/f'h{seed}-{dt:g}.json',out)
    print(seed,dt,[(m,sum(r['retained_continuously'] for r in rows if r['mode']==m),
                    sum(r['both_daughters_end_switched'] for r in rows if r['mode']==m))
                   for m in MODES],flush=True)
    return out


def main():
    OUT.mkdir(exist_ok=True)
    (OUT/'entry-checks').mkdir(exist_ok=True)
    inputs = [formation.OUT/'registration.json',formation.OUT/'comparison.json']
    cases = list(product(source.HISTORIES,formation.STEPS))
    E.write_json(OUT/'registration.json',dict(cases=cases, modes=MODES,entry=ENTRY,end=END,
        protocol_sha256=E.sha(PROTOCOL),code_sha256=E.sha(Path(__file__)),
        formation_code_sha256=E.sha(Path(formation.__file__)),
        inputs={str(p):E.sha(p) for p in inputs}))
    with ProcessPoolExecutor(max_workers=len(cases)) as pool:
        runs = list(pool.map(run,cases))
    result = {}
    for coarse,fine in zip(runs[::2],runs[1::2],strict=True):
        disagreements = []
        for a,b in zip(coarse['families'],fine['families'],strict=True):
            keys = ('mode','cue','address','mother_before_birth','daughters_at_birth',
                    'daughters_at_age1','daughters_at_age3','daughters_at_end',
                    'native_daughter_profiles','retained_continuously')
            if any(not np.array_equal(a[k],b[k]) for k in keys):
                disagreements.append([b['mode'],b['cue'],b['address']])
        result[str(fine['history'])] = dict(**fine, timestep_disagreements=disagreements)
    rows = [row for history in result.values() for row in history['families']]
    if any(sum(r['mode']==m for r in rows)!=20 for m in MODES):
        raise ValueError('Incomplete neighbor-switch cohort')
    E.write_json(OUT/'comparison.json',dict(histories=result))


if __name__=='__main__':
    main()
