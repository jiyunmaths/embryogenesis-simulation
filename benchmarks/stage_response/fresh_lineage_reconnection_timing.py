"""Scan reconnection times on both complete strong-cue developmental histories."""
from concurrent.futures import ProcessPoolExecutor
from itertools import product, repeat
from pathlib import Path
from types import FunctionType

import numpy as np

from . import fresh_lineage_reconnection as reconnect


isolation, E, source = reconnect.isolation, reconnect.E, reconnect.source
OUT = reconnect.OUT.with_name('fresh-lineage-reconnection-timing-v1')
PROTOCOL = E.REPO/'docs/fresh_lineage_reconnection_timing_protocol.md'
COARSE, FINE = [round(t/source.DT) for t in (source.SAMPLE,source.SNAPSHOT)]
LAST = round(source.STAGE/source.DT)
STEPS = isolation.formation.STEPS
CUES = isolation.CUES


def capture(case):
    frames = {}

    class Capture(isolation.LineageReadouts):
        def record(self,branches,volumes,addresses,groups,time,anchor=None):
            super().record(branches,volumes,addresses,groups,time,anchor)
            tick = round(time/source.DT)
            if tick<=LAST and tick%FINE==0 and abs(time-tick*source.DT)<1e-10:
                frames[tick] = (branches['lineage_blocked'].copy(), addresses.copy())

    fn = isolation.run
    run = FunctionType(fn.__code__,dict(fn.__globals__,LineageReadouts=Capture,OUT=OUT/'entry-checks'))
    run(case)
    seed,dt = case
    reproduced = E.R.read(OUT/'entry-checks'/f'h{seed}-{dt:g}.json')
    reference = E.R.read(isolation.OUT/f'h{seed}-{dt:g}.json')
    if reproduced['anchors']!=reference['anchors'] or LAST not in frames:
        raise ValueError('Failed to reproduce the continuously separated states')
    ticks = sorted(frames)
    counts = np.array([len(frames[t][1]) for t in ticks])
    values = np.zeros((len(ticks),3,32,len(CUES)))
    addresses = np.full((len(ticks),32),'',dtype='<U5')
    for j,tick in enumerate(ticks):
        y,addr = frames[tick]
        values[j,:,:counts[j]] = y
        addresses[j,:counts[j]] = addr
    np.savez_compressed(OUT/f'h{seed}-{dt:g}-inputs.npz',ticks=ticks,counts=counts,
                        values=values,addresses=addresses)
    return frames


def load_capture(case):
    seed,dt = case
    with np.load(OUT/f'h{seed}-{dt:g}-inputs.npz') as a:
        return {int(t):(y[:,:n],addr[:n].tolist())
                for t,n,y,addr in zip(a['ticks'],a['counts'],a['values'],a['addresses'],strict=True)}


def simulate(case,frames,ticks,stage):
    seed,dt = case
    directory = source.ROOT/f'h{seed}'
    events,mechanics = [E.R.read(directory/k) for k in ('events.json','mechanical-events.json')]
    limits = isolation.LineageReadouts()
    c = E.chemistry()
    first_division = events[31]['time']
    first_time = ticks[0]*source.DT
    ncol = len(ticks)*len(CUES)
    first_mixed = np.full(ncol,np.inf)
    first_loss = np.full(ncol,np.inf)
    mixed_at_reconnect = np.full(ncol,False)
    y = None
    initial,budget = np.empty(0),np.empty(0)
    maximum_budget = 0.
    injected = []
    names = {cell:address for event in mechanics for cell,address in
             zip(event['children'],event['child_addresses'],strict=True)}

    def inject(tick,addresses):
        nonlocal y,initial,budget
        branch,stored = frames[tick]
        if stored!=addresses:
            raise ValueError('Restore state has different living addresses')
        injected.append(tick)
        y = branch.copy() if y is None else np.concatenate((y,branch),axis=-1)
        initial = np.r_[initial,branch[2].sum(0)]
        budget = np.r_[budget,np.zeros(len(CUES))]

    def scorer(addresses):
        groups = [np.array([a[0]==str(bit) for a in addresses]) for bit in range(2)]

        def observe(y,v,time):
            n,g = y[:2]/v[:,None]
            labels = np.where((n>limits.hi)&(g<limits.gstar),1,
                              np.where((n<limits.lo)&(g>limits.gstar),-1,0))
            both = np.logical_and.reduce([np.any(labels[group]==k,axis=0)
                                         for group in groups for k in (1,-1)])
            current = slice(0,len(both))
            failed = ~both & np.isfinite(first_mixed[current])
            first_loss[current] = np.where(failed,np.minimum(first_loss[current],time),first_loss[current])
            first_mixed[current] = np.where(both,np.minimum(first_mixed[current],time),first_mixed[current])
            return labels,both

        return observe

    def at_knot(time,volumes,addresses,score,allow):
        tick = round(time/source.DT)
        if allow and tick in ticks and abs(time-tick*source.DT)<1e-10:
            inject(tick,addresses)
            _,mixed = score(y,volumes,time)
            mixed_at_reconnect[len(mixed)-len(CUES):len(mixed)] = mixed[-len(CUES):]

    with np.load(directory/'native-geometry.npz') as archive:
        for i in range(1,64):
            geom = E.R.REF.Geometry(archive,i)
            if geom.t[-1]<=first_time:
                continue
            left = max(first_time,float(geom.t[0]))
            va,ga = geom.sample(left)
            addresses = [names[cell] for cell in geom.ids]
            score = scorer(addresses)
            at_knot(left,va,addresses,score,True)
            score(y,va,left)
            q,u = (np.asarray(events[i-1][key]) for key in ('q_after','u_after'))
            for right in geom.t[geom.t>left]:
                vb,gb = geom.sample(right)
                budget += isolation.formation.advance(y,va,vb,ga,gb,q,u,c,None,right-left,dt,
                                                       dose_observer=score,start_time=left)
                maximum_budget = max(maximum_budget,float(abs(y[2].sum(0)-initial-budget).max()))
                at_knot(right,vb,addresses,score,i==63 or right<geom.t[-1])
                left,va,ga = float(right),vb,gb
            if i==63:
                break
            event = events[i]
            if event['ids_before']!=geom.ids or event['time']!=left:
                raise ValueError('Timing replay uses a different division clock')
            transfer = np.asarray(event['transfer'])
            np.testing.assert_allclose(transfer.sum(0),1.,atol=1e-12,rtol=0.)
            y = np.ascontiguousarray(transfer@y)
    terminal,_ = score(y,va,left)
    if (left!=source.END or injected!=list(ticks) or maximum_budget>=1e-8
            or not np.isfinite(y).all() or y.min()<=0):
        raise ValueError(f'Invalid timing continuation {case}, {injected}, {maximum_budget}')
    if LAST in ticks:
        prior = E.R.read(reconnect.OUT/f'h{seed}-{dt:g}.json')
        for j,cue in enumerate(CUES):
            if dict(zip(addresses,terminal[:,-len(CUES)+j],strict=True))!=prior['outcomes'][cue]['labels']:
                raise ValueError('The t=24 continuation does not reproduce the prior endpoint')
    rows = []
    for j,(tick,cue) in enumerate(product(ticks,CUES)):
        mix,loss = first_mixed[j],first_loss[j]
        rows.append(dict(tick=tick,cue=cue,
            first_joint_mixture=None if np.isinf(mix) else float(mix),
            first_loss=None if np.isinf(loss) else float(loss),
            mixed_at_reconnect=mixed_at_reconnect[j],
            passed=bool(mix<first_division and np.isinf(loss)),
            endpoint_lineages={str(bit):isolation.formation.counts(
                terminal[[a[0]==str(bit) for a in addresses],j]) for bit in range(2)}))
    report = dict(history=seed,dt=dt,phase=stage,budget_error=maximum_budget,
                  first_new_birth=first_division,rows=rows)
    E.write_json(OUT/f'h{seed}-{dt:g}-{stage}.json',report)
    print(case,stage,len(ticks),'reconnection times',flush=True)
    return report


def run_coarse(case,ticks):
    return simulate(case,capture(case),ticks,'coarse')


def run_fine(case,ticks):
    return simulate(case,load_capture(case),ticks,'fine')


def passes(reports,ticks):
    return {tick:sum(r['passed'] for v in reports for r in v['rows'] if r['tick']==tick)
            for tick in ticks}


def main():
    OUT.mkdir(exist_ok=True)
    (OUT/'entry-checks').mkdir(exist_ok=True)
    cases = list(product(source.HISTORIES,STEPS))
    source_delays = [E.R.read(source.ROOT/f'h{h}'/'events.json')[0]['time'] for h in source.HISTORIES]
    earliest = round(max(source_delays)/source.DT)
    start = ((earliest+COARSE-1)//COARSE)*COARSE
    ticks = tuple(range(start,LAST+1,COARSE))
    reference = reconnect.OUT/'comparison.json'
    E.write_json(OUT/'registration.json',dict(cases=cases,coarse_grid_steps=COARSE,
        fine_grid_steps=FINE,first_common_cleavage_tick=earliest,first_tested_tick=start,
        protocol_sha256=E.sha(PROTOCOL),code_sha256=E.sha(Path(__file__)),
        isolation_code_sha256=E.sha(Path(isolation.__file__)),reference_sha256=E.sha(reference)))
    expected = len(cases)*len(CUES)
    with ProcessPoolExecutor(max_workers=len(cases)) as pool:
        stage1 = list(pool.map(run_coarse,cases,repeat(ticks)))
        coarse = passes(stage1,ticks)
        upper = min(t for t in ticks if coarse[t]==expected)
        lo = max(((earliest+FINE-1)//FINE)*FINE,upper-COARSE)
        refined = tuple(range(lo,upper+1,FINE))
        E.write_json(OUT/'coarse-screen.json',dict(upper=upper,counts={str(t):v for t,v in coarse.items()},
                                                 refined=refined))
        stage2 = list(pool.map(run_fine,cases,repeat(refined)))
    fine = passes(stage2,refined)
    if any(fine[t]!=coarse[t] for t in set(refined)&set(ticks)):
        raise RuntimeError('The finer scan disagrees at a shared return time')
    earliest_passing = min(t for t,v in fine.items() if v==expected)
    combined = coarse|fine
    E.write_json(OUT/'comparison.json',dict(earliest_tick=earliest_passing,
            earliest_time=earliest_passing*source.DT,expected=expected,
            counts={str(t):v for t,v in sorted(combined.items())},fine=stage2))
    print('Earliest common reconnection',earliest_passing*source.DT,flush=True)


if __name__=='__main__':
    main()
