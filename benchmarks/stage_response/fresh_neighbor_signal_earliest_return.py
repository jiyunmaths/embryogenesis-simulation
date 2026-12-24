"""Find the earliest native return that preserves the redirected profiles."""
from concurrent.futures import ProcessPoolExecutor
from itertools import product, repeat
from pathlib import Path
from types import FunctionType

import numpy as np

from . import fresh_neighbor_signal_switchback as switchback


formation, source, E = switchback.formation, switchback.source, switchback.E
OUT = switchback.OUT.with_name('fresh-neighbor-signal-earliest-return-v1')
PROTOCOL = E.REPO/'docs/fresh_neighbor_signal_earliest_return_protocol.md'
FIRST, LAST = [round(t/source.DT) for t in (formation.ENTRY, formation.END)]
COARSE, FINE = [round(t/source.DT) for t in (source.SAMPLE,source.SNAPSHOT)]
COARSE_TICKS = tuple(range(FIRST,LAST+1,COARSE))
MODES = switchback.MODES
NATIVE = len(source.ARMS)


def capture(case):
    seed, dt = case
    frames = {}

    def record(time, native, crossed):
        tick = round(time/source.DT)
        if (FIRST<=tick<=LAST and (tick-FIRST)%FINE==0
                and abs(time-tick*source.DT)<1e-10):
            frames[tick] = (native.copy(), crossed.copy())

    class Recorder(formation.RecipientReplay):
        def observer(self, initial, va, vb, ga, gb, a, b):
            if a==formation.ENTRY:
                record(a,initial,self.y[:,1])
            update = super().observer(initial,va,vb,ga,gb,a,b)

            def observe(native,volumes,t):
                update(native,volumes,t)
                if abs(t-b)<1e-10:
                    record(b,native,self.y[:,1])
            return observe

    fn = formation.run
    runner = FunctionType(fn.__code__,dict(fn.__globals__,RecipientReplay=Recorder,OUT=OUT/'entry-checks'))
    output = runner(case)
    if set(frames)!=set(range(FIRST,LAST+1,FINE)):
        raise ValueError('Missing dense return states')
    prior = E.R.read(formation.OUT/f'h{seed}-{dt:g}.json')
    if output['arms']!=prior['arms']:
        raise ValueError('Rebuilt native and crossed states change the registered labels')
    geometry = source.ROOT/f'h{seed}'
    reference = E.R.read(geometry/'observations'/f'{LAST:06}.json')
    t24 = E.R.read(switchback.OUT/f'h{seed}-{dt:g}.json')
    with np.load(switchback.OUT/f'h{seed}-{dt:g}-entry.npz') as data:
        if reference['addresses']!=data['addresses'].tolist():
            raise ValueError('The archived entry uses different addresses')
        for row in t24['families']:
            cue = source.ARMS.index(row['cue'])
            slot = reference['addresses'].index(row['address'])
            size = 3 if row['mode']==MODES[0] else 2
            np.testing.assert_array_equal(frames[LAST][1][:size,slot,cue],
                                          data['initial'][:size,slot,row['column']])
    selected = [{k:r[k] for k in ('cue','address','mode','switched','native')}
                for r in t24['families']]
    np.savez_compressed(OUT/f'h{seed}-{dt:g}-handoff-inputs.npz',
                        ticks=sorted(frames),frames=np.stack([frames[k] for k in sorted(frames)]),
                        addresses=reference['addresses'])
    return frames, selected, reference['addresses']


def load_capture(case):
    seed,dt = case
    with np.load(OUT/f'h{seed}-{dt:g}-handoff-inputs.npz') as a:
        frames = dict(zip(a['ticks'].tolist(),a['frames'],strict=True))
        addresses = a['addresses'].tolist()
    source_rows = E.R.read(switchback.OUT/f'h{seed}-{dt:g}.json')['families']
    selected = [{k:r[k] for k in ('cue','address','mode','switched','native')} for r in source_rows]
    return frames, selected, addresses


def simulate(case, captured, ticks, stage):
    seed,dt = case
    frames, selected, entry_addresses = captured
    original = source.ROOT/f'h{seed}'
    events,mechanics = [E.R.read(original/name) for name in ('events.json','mechanical-events.json')]
    chemistry = E.chemistry()
    model = E.network(1)
    lo,hi = E.PRIMARY
    xm = model.alpha/(1+(2*model.K)**-4)
    gstar = model.uniform()[1]

    def classify(n,g):
        return np.where((n>hi*xm)&(g<gstar),1,np.where((n<lo*xm)&(g>gstar),-1,0))

    cue = np.array([source.ARMS.index(x['cue']) for x in selected])
    slots = np.array([entry_addresses.index(x['address']) for x in selected])
    copy_ligand = np.array([x['mode']==MODES[0] for x in selected])
    tests = [dict(**target,tick=t) for t in ticks for target in selected]
    expected = np.array([x['switched'] for x in tests])
    n = len(selected)
    after_birth_exit = np.zeros((len(tests),2),dtype=bool)
    return_label = np.full(len(tests),2)
    last = np.full((len(tests),3),2)
    newborn = np.full((len(tests),2),2)
    lookup = dict(zip(events[30]['ids_after'],entry_addresses,strict=True))
    q,u = (np.asarray(events[30][k]) for k in ('q_after','u_after'))
    y = np.ascontiguousarray(frames[FIRST][0][:,:,:NATIVE])
    initial_ligand = y[2].sum(0)
    budget = np.zeros(y.shape[-1])
    max_budget = max_native_error = 0.
    injected = 0

    def inject(tick,volumes):
        nonlocal y, budget, initial_ligand, injected, max_native_error
        native,crossed = frames[tick]
        max_native_error = max(max_native_error,float(abs(np.log(y[:,:,:NATIVE]/native[:,:,:NATIVE])).max()))
        branch = y[:,:,cue].copy()
        branch[:2,slots,np.arange(n)] = crossed[:2,slots,cue]
        branch[2,slots[copy_ligand],np.flatnonzero(copy_ligand)] = crossed[2,slots[copy_ligand],cue[copy_ligand]]
        y = np.concatenate((y,branch),axis=-1)
        budget = np.r_[budget,np.zeros(n)]
        initial_ligand = np.r_[initial_ligand,branch[2].sum(0)]
        return_label[injected:injected+n] = classify(*(branch[:2,slots,np.arange(n)]/volumes[slots]))
        injected += n

    def route(addresses,has_daughters):
        indices = {a:i for i,a in enumerate(addresses)}
        rows = []
        for i, x in enumerate(tests):
            a = x['address']
            if a in indices:
                rows.append((i,0,indices[a]))
            elif has_daughters:
                rows.extend((i,member,indices[a+bit]) for member,bit in enumerate(('0','1'),1))
            else:
                raise ValueError('Missing mother')
        target,member,slot = np.asarray(rows).T
        daughters = member>0

        def score(amounts,volumes,time):
            active = target<injected
            t,m,s = target[active],member[active],slot[active]
            v = classify(*(amounts[:2,s,t+NATIVE]/volumes[s]))
            last[t,m] = v
            if has_daughters:
                born = daughters[active]
                td,md = t[born],m[born]-1
                first = newborn[td,md]==2
                newborn[td,md] = np.where(first,v[born],newborn[td,md])
                after_birth_exit[td,md] |= v[born]!=expected[td]
        return score

    with np.load(original/'native-geometry.npz') as a:
        for i in range(31,64):
            geo = E.R.REF.Geometry(a,i)
            left = formation.ENTRY if i==31 else float(geo.t[0])
            va,ga = geo.sample(left)
            addresses = [lookup[cell] for cell in geo.ids]
            score = route(addresses,i>31)
            if i==31 and FIRST in ticks:
                inject(FIRST,va)
            score(y,va,left)
            for right in geo.t[geo.t>left]:
                vb,gb = geo.sample(right)
                budget += formation.advance(y,va,vb,ga,gb,q,u,chemistry,None,right-left,dt,
                                             dose_observer=score,start_time=left)
                max_budget = max(max_budget,float(abs(y[2].sum(0)-initial_ligand-budget).max()))
                if i==31 and right<=formation.END+1e-10:
                    tick = round(right/source.DT)
                    if tick in ticks and abs(right-tick*source.DT)<1e-10:
                        inject(tick,vb)
                        score(y,vb,right)
                left,va,ga = float(right),vb,gb
            if i==63:
                break
            e,m = events[i],mechanics[i]
            if e['ids_before']!=geo.ids or e['time']!=left:
                raise ValueError('Invalid source abscission')
            transfer = np.asarray(e['transfer'])
            np.testing.assert_allclose(transfer.sum(0),1.,atol=1e-12,rtol=0.)
            q,u = transfer@q,transfer@u
            y = np.ascontiguousarray(transfer@y)
            lookup.update(zip(m['children'],m['child_addresses'],strict=True))
    archived = E.R.read(original/'observations'/f'{round(source.END/source.DT):06}.json')
    if (addresses!=archived['addresses'] or left!=source.END or injected!=len(tests)
            or max_budget>=1e-8 or max_native_error>=1e-8 or np.any(last==2)
            or np.any(return_label==2) or np.any(newborn==2)
            or not np.isfinite(y).all() or y.min()<=0):
        raise ValueError(f'Failed complete continuation, budget or native check {case} {max_budget} {max_native_error}')
    if not np.array_equal(formation.marker_labels(y[:,:,:NATIVE],va,chemistry),
                          formation.labels(np.asarray(archived['concentrations']))):
        raise ValueError('Native terminal labels changed')
    rows = [dict(test,return_label=return_label[j],mother_before_birth=last[j,0],
                 daughters_at_birth=newborn[j],daughters_at_end=last[j,1:],
                 passed=bool(last[j,0]==expected[j] and not after_birth_exit[j].any()))
            for j,test in enumerate(tests)]
    if any(r['tick']==LAST and not r['passed'] for r in rows):
        raise ValueError('The known t=24 return failed')
    report = dict(history=seed,dt=dt,stage=stage,max_budget_error=max_budget,
                  max_native_log_error=max_native_error,rows=rows)
    E.write_json(OUT/f'h{seed}-{dt:g}-{stage}.json',report)
    print(case,stage,len(tests),'continuations',flush=True)
    return report


def coarse(case):
    return simulate(case,capture(case),COARSE_TICKS,'coarse')


def fine(case,ticks):
    return simulate(case,load_capture(case),ticks,'fine')


def counts_by_tick(reports,ticks):
    return {tick:{mode:sum(r['passed'] for x in reports for r in x['rows']
                           if r['mode']==mode and r['tick']==tick) for mode in MODES}
            for tick in ticks}


def minima(counts):
    # Each of the 20 targets is represented on both chemistry clocks.
    return {name:min(t for t,v in counts.items() if all(v[mode]==40 for mode in modes))
            for name,modes in [('common',MODES),*((m,(m,)) for m in MODES)]}


def main():
    OUT.mkdir(exist_ok=True)
    (OUT/'entry-checks').mkdir(exist_ok=True)
    cases = list(product(source.HISTORIES,formation.STEPS))
    E.write_json(OUT/'registration.json',dict(cases=cases,coarse_ticks=COARSE,fine_ticks=FINE,
        protocol_sha256=E.sha(PROTOCOL),code_sha256=E.sha(Path(__file__)),
        formation_code_sha256=E.sha(Path(formation.__file__)),
        input_sha256=E.sha(switchback.OUT/'comparison.json')))
    with ProcessPoolExecutor(max_workers=len(cases)) as pool:
        stage1 = list(pool.map(coarse,cases))
        coarse_counts = counts_by_tick(stage1,COARSE_TICKS)
        selected = minima(coarse_counts)
        if min(selected.values())==FIRST:
            raise ValueError('No earlier comparison for a threshold')
        intervals = sorted({t for hi in selected.values() for t in range(hi-COARSE,hi+1,FINE)})
        E.write_json(OUT/'coarse-screen.json',dict(minimum_ticks=selected,
                     counts={str(t):x for t,x in coarse_counts.items()},refinement_ticks=intervals))
        stage2 = list(pool.map(fine,cases,repeat(intervals)))
    fine_counts = counts_by_tick(stage2,intervals)
    for tick in set(COARSE_TICKS)&set(intervals):
        if coarse_counts[tick]!=fine_counts[tick]:
            raise RuntimeError('Confirmed return disagrees with the coarse batch')
    combined = coarse_counts|fine_counts
    thresholds = minima(combined)
    disagreement = {}
    for coarse_run,fine_run in zip(stage2[::2],stage2[1::2],strict=True):
        disagreement[str(fine_run['history'])] = [dict(tick=b['tick'],cue=b['cue'],
            address=b['address'],mode=b['mode']) for a,b in
            zip(coarse_run['rows'],fine_run['rows'],strict=True) if a['passed']!=b['passed']]
    E.write_json(OUT/'comparison.json',dict(minimum_ticks=thresholds,
        minimum_times={m:t*source.DT for m,t in thresholds.items()},timestep_disagreements=disagreement,
        counts={str(t):combined[t] for t in sorted(combined)}))
    print('Earliest tested returns', {m:t*source.DT for m,t in thresholds.items()},flush=True)


if __name__=='__main__':
    main()
