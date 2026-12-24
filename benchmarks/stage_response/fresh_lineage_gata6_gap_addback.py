"""Add the isolated GATA6 contrast to the two failed NANOG-gap starts."""
from concurrent.futures import ProcessPoolExecutor
from itertools import product, repeat
from pathlib import Path
from types import FunctionType

import numpy as np

from . import fresh_lineage_nanog_gap as nanog_gap


E, source, timing = nanog_gap.E, nanog_gap.source, nanog_gap.timing
OUT = nanog_gap.OUT.with_name('fresh-lineage-gata6-gap-addback-v1')
PROTOCOL = E.REPO/'docs/fresh_lineage_gata6_gap_addback_protocol.md'
TARGETS = (1302,1303)
CUE = 'strong0'


def run(case,tick):
    seed,dt = case
    intact,isolated,addresses,volumes = nanog_gap.reset.reconstruct_two_cell(case,tick)
    index = timing.CUES.index(CUE)
    intact,isolated = [y[:,:,index:index+1] for y in (intact,isolated)]
    v = volumes[:,None]
    means = (intact[:2]/v).mean(axis=1,keepdims=True)
    concentrations = isolated[:2]/v
    gaps = concentrations[:,0:1] - concentrations[:,1:2]
    updated = (means + gaps*np.array([.5,-.5])[None,:,None])*v
    nanog_only = intact.copy()
    nanog_only[0] = updated[0]
    added = nanog_only.copy()
    added[1] = updated[1]
    np.testing.assert_allclose((added[:2]/v).mean(axis=1,keepdims=True),means,atol=2e-15,rtol=0.)
    np.testing.assert_allclose(added[:2,0]/v[0]-added[:2,1]/v[1],gaps[:,0],atol=2e-15,rtol=0.)
    np.testing.assert_array_equal(added[2],intact[2])
    fn = timing.simulate
    runner = FunctionType(fn.__code__,dict(fn.__globals__,OUT=OUT,CUES=(CUE,)))
    control = runner(case,{tick:(nanog_only,addresses)},(tick,),'nanog_only')
    ref = E.R.read(nanog_gap.OUT/f'h{seed}-{dt:g}-summary.json')
    prior = next(row for row in ref['result']['rows'] if row['cue']==CUE)
    if control['rows'][0]['passed'] or control['rows'][0]['endpoint_lineages']!=prior['endpoint_lineages']:
        raise ValueError('The NANOG-only failure did not reproduce')
    result = runner(case,{tick:(added,addresses)},(tick,),'gata6_addback')
    report = dict(history=seed,dt=dt,tick=tick,control=control,result=result,
                  intact_marker_mean=means[:,0,0],signed_isolated_gaps=gaps[:,0,0])
    E.write_json(OUT/f'h{seed}-{dt:g}-summary.json',report)
    return report


def main():
    OUT.mkdir(exist_ok=True)
    prior = nanog_gap.OUT/'comparison.json'
    tick = E.R.read(prior)['histories'][str(TARGETS[0])]['tick']
    cases = list(product(TARGETS,timing.STEPS))
    inputs = [prior,nanog_gap.OUT/'registration.json']
    inputs.extend(nanog_gap.OUT/f'h{seed}-{dt:g}-summary.json' for seed,dt in cases)
    E.write_json(OUT/'registration.json',dict(cases=cases,tick=tick,cue=CUE,
        protocol_sha256=E.sha(PROTOCOL),code_sha256=E.sha(Path(__file__)),
        reconstruction_code_sha256=E.sha(Path(nanog_gap.reset.__file__)),
        continuation_code_sha256=E.sha(Path(timing.__file__)),inputs={str(p):E.sha(p) for p in inputs}))
    with ProcessPoolExecutor(max_workers=len(cases)) as pool:
        results = list(pool.map(run,cases,repeat(tick)))
    by_history = {}
    for a,b in zip(results[::2],results[1::2],strict=True):
        agree = all(a['result']['rows'][0][key]==b['result']['rows'][0][key]
                    for key in ('passed','endpoint_lineages'))
        by_history[str(b['history'])] = dict(**b,timesteps_agree=agree)
    E.write_json(OUT/'comparison.json',dict(histories=by_history))
    print({h:v['result']['rows'][0]['passed'] for h,v in by_history.items()},flush=True)


if __name__=='__main__':
    main()
