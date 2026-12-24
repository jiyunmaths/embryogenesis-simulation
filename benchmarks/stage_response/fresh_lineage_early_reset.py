"""Reset one early chemical species before the lineages reconnect."""
from concurrent.futures import ProcessPoolExecutor
from itertools import product, repeat
from pathlib import Path
from types import FunctionType

import numpy as np

from . import fresh_lineage_reconnection_timing as timing


E, source, isolation = timing.E, timing.source, timing.isolation
OUT = timing.OUT.with_name('fresh-lineage-early-reset-v1')
PROTOCOL = E.REPO/'docs/fresh_lineage_early_reset_protocol.md'
RESETS = {'carry_all': (), 'reset_NANOG': (0,), 'reset_GATA6': (1,),
          'reset_ligand': (2,), 'reset_all': (0,1,2)}


def reconstruct_two_cell(case,tick):
    seed,dt = case
    folder = source.ROOT/f'h{seed}'
    first = E.R.read(folder/'observations'/'000000.json')
    event = E.R.read(folder/'events.json')[0]
    mechanics = E.R.read(folder/'mechanical-events.json')[0]
    c = E.chemistry()
    v = np.asarray(first['volumes'])
    q,u = c['eta']*v,(1-c['theta'])*c['eta']*v
    y0 = np.asarray(first['concentrations'])[[0,0]].transpose(1,2,0)*np.stack(
        (v,v,c['eta']*v))[...,None]
    time = tick*source.DT

    def advance_until(y,geo,end,q,u,blocked):
        left = float(geo.t[0])
        va,ga = geo.sample(left)
        knots = sorted(set(geo.t[(geo.t>left)&(geo.t<end)])|{end})
        for right in knots:
            vb,gb = geo.sample(right)
            a,b = (np.zeros_like(ga),np.zeros_like(gb)) if blocked else (ga,gb)
            isolation.formation.advance(y,va,vb,a,b,q,u,c,None,right-left,dt)
            left,va,ga = right,vb,gb
        return y

    with np.load(folder/'native-geometry.npz') as archive:
        first_geo,two_geo = [E.R.REF.Geometry(archive,i) for i in (0,1)]
        if (first_geo.t[-1]!=event['time'] or two_geo.t[0]!=event['time']
                or not two_geo.t[0]<time<two_geo.t[-1]):
            raise ValueError('Reset is outside the first two-cell epoch')
        advance_until(y0,first_geo,event['time'],q,u,False)
        transfer = np.asarray(event['transfer'])
        q,u = transfer@q,transfer@u
        np.testing.assert_allclose(q,event['q_after'],atol=1e-12,rtol=0.)
        np.testing.assert_allclose(u,event['u_after'],atol=1e-12,rtol=0.)
        both = np.ascontiguousarray(transfer@y0)
        names = dict(zip(mechanics['children'],mechanics['child_addresses'],strict=True))
        addresses = [names[cell] for cell in two_geo.ids]
        if event['ids_after']!=two_geo.ids:
            raise ValueError('Handoff and two-cell geometry are out of order')
        dose = isolation.formation.STRONG*both[0,:,0].mean()
        for j,a in enumerate(addresses):
            both[0,j] += (1 if a=='0' else -1)*dose*np.array([1.,-1.])
        intact = advance_until(both.copy(),two_geo,time,q,u,False)
        isolated = advance_until(both.copy(),two_geo,time,q,u,True)
        volumes,_ = two_geo.sample(time)
    return intact,isolated,addresses,volumes


def run(case,tick):
    seed,dt = case
    entry = timing.E.R.read(timing.OUT/f'h{seed}-{dt:g}-fine.json')
    reference = [row for row in entry['rows'] if row['tick']==tick]
    with np.load(timing.OUT/f'h{seed}-{dt:g}-inputs.npz') as data:
        j = np.searchsorted(data['ticks'],tick)
        if data['ticks'][j]!=tick or data['counts'][j]!=2:
            raise ValueError('Missing qualified two-cell start')
        saved_state,saved_addresses = data['values'][j,:,:2],data['addresses'][j,:2].tolist()
    intact,isolated,addresses,volumes = reconstruct_two_cell(case,tick)
    if addresses!=saved_addresses:
        raise ValueError('Mismatch in two-cell address order')
    np.testing.assert_allclose(isolated,saved_state,rtol=1e-12,atol=1e-14)
    fn = timing.simulate
    simulate = FunctionType(fn.__code__,dict(fn.__globals__,OUT=OUT))
    outcomes = {}
    for arm,species in RESETS.items():
        handoff = saved_state.copy()
        if species:
            i = list(species)
            handoff[i] = intact[i]
        outcomes[arm] = simulate(case,{tick:(handoff,addresses)},(tick,),arm)
    if outcomes['carry_all']['rows']!=reference:
        # A separate batch can differ by one scored step at the onset.
        for a,b in zip(outcomes['carry_all']['rows'],reference,strict=True):
            if any(a[k]!=b[k] for k in ('cue','passed','endpoint_lineages')):
                raise ValueError('No-reset control did not reproduce the registered result')
    intact_final = E.R.read(isolation.OUT/f'h{seed}-{dt:g}.json')['anchors']['t31.5']['intact']
    for row in outcomes['reset_all']['rows']:
        if row['passed'] or row['endpoint_lineages']!=intact_final[row['cue']]['lineages']:
            raise ValueError('Resetting all species did not reproduce the intact outcome')
    c = E.chemistry()
    scale = np.stack((volumes,volumes,c['eta']*volumes))[...,None]
    summary = dict(history=seed,dt=dt,addresses=addresses,isolated=isolated/scale,
                   intact=intact/scale,outcomes=outcomes)
    E.write_json(OUT/f'h{seed}-{dt:g}-summary.json',summary)
    return summary


def main():
    OUT.mkdir(exist_ok=True)
    cases = list(product(source.HISTORIES,timing.STEPS))
    reference = timing.OUT/'comparison.json'
    tick = E.R.read(reference)['earliest_tick']
    if abs(tick*source.DT-3.99375)>1e-10:
        raise ValueError('Unexpected registered time')
    inputs = [reference,timing.OUT/'registration.json']
    inputs.extend(timing.OUT/f'h{seed}-{dt:g}-{kind}' for seed,dt in cases
                  for kind in ('fine.json','inputs.npz'))
    E.write_json(OUT/'registration.json',dict(cases=cases,tick=tick,resets=RESETS,
        protocol_sha256=E.sha(PROTOCOL),code_sha256=E.sha(Path(__file__)),
        continuation_code_sha256=E.sha(Path(timing.__file__)),inputs={str(p):E.sha(p) for p in inputs}))
    with ProcessPoolExecutor(max_workers=len(cases)) as pool:
        runs = list(pool.map(run,cases,repeat(tick)))
    histories = {}
    for a,b in zip(runs[::2],runs[1::2],strict=True):
        differences = {arm:[r['cue'] for old,r in zip(a['outcomes'][arm]['rows'],data['rows'],strict=True)
                            if any(old[k]!=r[k] for k in ('passed','endpoint_lineages'))]
                       for arm,data in b['outcomes'].items()}
        histories[str(b['history'])] = dict(**b,timestep_disagreements=differences)
    E.write_json(OUT/'comparison.json',dict(time=tick*source.DT,histories=histories))
    print({arm:sum(row['passed'] for run in histories.values()
                   for row in run['outcomes'][arm]['rows']) for arm in RESETS},flush=True)


if __name__=='__main__':
    main()
