"""Reset individual markers in intermediate neighbor-redirected mothers."""
from concurrent.futures import ProcessPoolExecutor
from itertools import product, repeat
from pathlib import Path
from types import FunctionType

import numpy as np

from . import fresh_neighbor_signal_earliest_return as earliest


E, source = earliest.E, earliest.source
OUT = earliest.OUT.with_name('fresh-neighbor-signal-marker-reset-v1')
PROTOCOL = E.REPO/'docs/fresh_neighbor_signal_marker_reset_protocol.md'
CONTROLS = {'intact': (), 'reset_NANOG': (0,), 'reset_GATA6': (1,), 'reset_both': (0,1)}


def run(case, tick):
    seed,dt = case
    frames, selected, addresses = earliest.load_capture(case)
    prior = E.R.read(earliest.OUT/f'h{seed}-{dt:g}-fine.json')
    intermediate = {(r['cue'],r['address']) for r in prior['rows']
                    if r['tick']==tick and r['mode']=='native_local_ligand'
                    and r['return_label']==0 and r['passed']}
    targets = [r for r in selected if r['mode']=='native_local_ligand'
               and (r['cue'],r['address']) in intermediate]
    if not targets or len(targets)!=len(intermediate):
        raise ValueError('Missing matched intermediate mother')
    native,crossed = frames[tick]
    perturbations = []
    with np.load(source.ROOT/f'h{seed}'/'native-geometry.npz') as archive:
        volumes, _ = E.R.REF.Geometry(archive,31).sample(tick*source.DT)
    for r in targets:
        j, k = addresses.index(r['address']), source.ARMS.index(r['cue'])
        volume = volumes[j]
        perturbations.append(dict(cue=r['cue'],address=r['address'],switched=r['switched'],
            volume=volume,native_NG=native[:2,j,k]/volume,crossed_NG=crossed[:2,j,k]/volume))
    fn = earliest.simulate
    simulate = FunctionType(fn.__code__,dict(fn.__globals__,OUT=OUT))
    outcomes = {}
    for key, species in CONTROLS.items():
        state = crossed.copy()
        for marker in species:
            state[marker] = native[marker]
        report = simulate(case, (frames|{tick:(native,state)}, targets, addresses), (tick,), key)
        outcomes[key] = report['rows']
    if any(not row['passed'] for row in outcomes['intact']):
        raise ValueError('Crossed marker control failed to reproduce inheritance')
    if any(row['passed'] or row['daughters_at_end'].tolist()!=[row['native']]*2
           for row in outcomes['reset_both']):
        raise ValueError('Double reset changed a native daughter endpoint')
    result = dict(history=seed,dt=dt,tick=tick,markers=perturbations,outcomes=outcomes)
    E.write_json(OUT/f'h{seed}-{dt:g}-summary.json',result)
    return result


def main():
    OUT.mkdir(exist_ok=True)
    reference = earliest.OUT/'comparison.json'
    tick = E.R.read(reference)['minimum_ticks']['common']
    if abs(tick*source.DT-21.39375)>1e-10:
        raise ValueError('Expected the registered t=21.39375 state')
    cases = list(product(source.HISTORIES,earliest.formation.STEPS))
    inputs = [reference, earliest.OUT/'registration.json']
    inputs.extend(earliest.OUT/f'h{seed}-{dt:g}-{kind}'
                  for seed,dt in cases for kind in ('fine.json','handoff-inputs.npz'))
    E.write_json(OUT/'registration.json',dict(cases=cases,tick=tick,arms=list(CONTROLS),
        protocol_sha256=E.sha(PROTOCOL),code_sha256=E.sha(Path(__file__)),
        continuation_code_sha256=E.sha(Path(earliest.__file__)),
        inputs={str(path):E.sha(path) for path in inputs}))
    with ProcessPoolExecutor(max_workers=len(cases)) as pool:
        results = list(pool.map(run,cases,repeat(tick)))
    comparison = {}
    for coarse,fine in zip(results[::2],results[1::2],strict=True):
        mismatches = []
        for arm,rows in fine['outcomes'].items():
            for a,b in zip(coarse['outcomes'][arm],rows,strict=True):
                if any(not np.array_equal(a[k],b[k]) for k in a):
                    mismatches.append([arm,b['cue'],b['address']])
        comparison[str(fine['history'])] = dict(**fine,timestep_disagreements=mismatches)
    if sum(len(run['markers']) for run in comparison.values())!=8:
        raise ValueError('The comparison requires eight intermediate mothers')
    E.write_json(OUT/'comparison.json',dict(histories=comparison))
    print({arm:sum(r['passed'] for x in comparison.values() for r in x['outcomes'][arm])
           for arm in CONTROLS},flush=True)


if __name__=='__main__':
    main()
