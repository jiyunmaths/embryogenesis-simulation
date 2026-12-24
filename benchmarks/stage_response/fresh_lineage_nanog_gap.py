"""Give intact embryos the isolated NANOG contrast at unchanged mean."""
from concurrent.futures import ProcessPoolExecutor
from itertools import product, repeat
from pathlib import Path
from types import FunctionType

import numpy as np

from . import fresh_lineage_early_reset as reset


E, source, timing = reset.E, reset.source, reset.timing
OUT = reset.OUT.with_name('fresh-lineage-nanog-gap-v1')
PROTOCOL = E.REPO/'docs/fresh_lineage_nanog_gap_protocol.md'


def run(case,tick):
    seed,dt = case
    intact,isolated,addresses,volumes = reset.reconstruct_two_cell(case,tick)
    source_result = E.R.read(reset.OUT/f'h{seed}-{dt:g}-summary.json')
    native_N = intact[0]/volumes[:,None]
    isolated_N = isolated[0]/volumes[:,None]
    mean = native_N.mean(0)
    gap = isolated_N[0]-isolated_N[1]
    adjusted = intact.copy()
    adjusted[0] = (mean+np.array([1.,-1.])[:,None]*gap/2)*volumes[:,None]
    actual = adjusted[0]/volumes[:,None]
    np.testing.assert_allclose(actual.mean(0),mean,atol=2e-15,rtol=0.)
    np.testing.assert_allclose(actual[0]-actual[1],gap,atol=2e-15,rtol=0.)
    np.testing.assert_array_equal(adjusted[1:],intact[1:])
    if addresses!=source_result['addresses']:
        raise ValueError('Two-cell address order differs')
    np.testing.assert_array_equal(native_N,np.asarray(source_result['intact'])[0])
    np.testing.assert_array_equal(isolated_N,np.asarray(source_result['isolated'])[0])
    fn = timing.simulate
    simulate = FunctionType(fn.__code__,dict(fn.__globals__,OUT=OUT))
    control = simulate(case,{tick:(intact,addresses)},(tick,),'intact')
    for a,b in zip(control['rows'],source_result['outcomes']['reset_all']['rows'],strict=True):
        if a['passed'] or a['endpoint_lineages']!=b['endpoint_lineages']:
            raise ValueError('Intact control did not reproduce original endpoints')
    result = simulate(case,{tick:(adjusted,addresses)},(tick,),'gap_only')
    out = dict(history=seed,dt=dt,tick=tick,addresses=addresses,
               native_N=native_N,isolated_N=isolated_N,adjusted_N=actual,
               total_N_amount_change=adjusted[0].sum(0)-intact[0].sum(0),
               result=result,isolated_positive_control=source_result['outcomes']['carry_all']['rows'])
    E.write_json(OUT/f'h{seed}-{dt:g}-summary.json',out)
    return out


def main():
    OUT.mkdir(exist_ok=True)
    reference = reset.OUT/'comparison.json'
    tick = round(E.R.read(reference)['time']/source.DT)
    cases = list(product(source.HISTORIES,timing.STEPS))
    inputs = [reference,reset.OUT/'registration.json']
    inputs.extend(reset.OUT/f'h{seed}-{dt:g}-summary.json' for seed,dt in cases)
    E.write_json(OUT/'registration.json',dict(cases=cases,tick=tick,
        protocol_sha256=E.sha(PROTOCOL),code_sha256=E.sha(Path(__file__)),
        reconstruction_code_sha256=E.sha(Path(reset.__file__)),
        continuation_code_sha256=E.sha(Path(timing.__file__)),inputs={str(p):E.sha(p) for p in inputs}))
    with ProcessPoolExecutor(max_workers=len(cases)) as pool:
        rows = list(pool.map(run,cases,repeat(tick)))
    histories = {}
    for a,b in zip(rows[::2],rows[1::2],strict=True):
        disagreed = [fine['cue'] for coarse,fine in zip(a['result']['rows'],b['result']['rows'],strict=True)
                     if any(coarse[k]!=fine[k] for k in ('passed','endpoint_lineages'))]
        histories[str(b['history'])] = dict(**b,timestep_disagreements=disagreed)
    E.write_json(OUT/'comparison.json',dict(histories=histories))
    print('Successful gap-only starts',sum(x['passed'] for y in histories.values()
                                          for x in y['result']['rows']),flush=True)


if __name__=='__main__':
    main()
