"""Match pocket-volume distributions before integrating any hydraulic dynamics."""
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import root

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from benchmarks import blastocyst_resolved_conductance_noise as rc

OUT = rc.BENCH_ROOT / 'blastocyst-matched-pocket-size-v1'
OLD = rc.BENCH_ROOT / 'blastocyst-intermediate-conductance-v1'
PRIOR = HERE.parent / '2026-12-02-intermediate-conductance'


def read(path):
    return json.loads(path.read_text())


def save(path, value):
    temp = path.with_suffix('.tmp')
    rc.write_json(temp, value)
    temp.replace(path)


def network(tag):
    emb = rc.pn.reconstruct_power_embryo(rc.checkpoint_paths()[tag])
    areas = np.asarray(emb['areas_p'])
    native = rc.area_seed_volumes(emb, 1)
    k = rc.sealed_keff(emb)
    assert np.allclose(k, k.T) and np.max(np.abs(k.sum(axis=1))) < 1e-9
    np.savez_compressed(OUT / f'{tag}_network.npz', matrix=k, native=native, area=areas,
                        contact_ids=emb['ids'][emb['pairs']])
    return tag


def match(native, tag):
    orders = [np.sort(v / rc.VSTAR) for v in native.values()]
    count = len(native[tag])
    rank = np.linspace(0., 1., count-2)
    interior = np.mean([np.interp(rank, np.linspace(0., 1., len(v)-2), v[:-2]) for v in orders], axis=0)
    top = np.mean([v[-2:] for v in orders], axis=0)
    sd = np.sqrt(np.mean([v.var() for v in orders]))
    span = interior[-1] - interior[0]
    z = (interior - interior[0]) / span

    def volumes(coefficients):
        a, b = coefficients
        return np.r_[interior + span*z*(1-z)*(a+b*z), top]

    def residual(coefficients):
        v = volumes(coefficients)
        return [(v.mean()-1)/sd, np.mean((v-1)**2)/sd**2-1]

    fit = root(residual, [0., 0.])
    values = volumes(fit.x)
    assert fit.success and np.max(np.abs(residual(fit.x))) < 1e-10
    assert values[0] > 0 and np.all(np.diff(values) > 0)
    order = np.argsort(native[tag], kind='stable')
    assigned = np.empty_like(values)
    assigned[order] = values * rc.VSTAR
    return assigned


def describe(v):
    v = np.sort(v / rc.VSTAR)
    return dict(n=len(v), mean=v.mean(), sd=v.std(), min=v[0], max=v[-1], runner_up=v[-2],
                lead=v[-1]-v[-2], percentiles=np.percentile(v, np.arange(101)))


def main():
    OUT.mkdir(exist_ok=True)
    pins = rc.pins()
    assert pins == read(OLD/'inputs.json')['inputs']
    with ProcessPoolExecutor(7) as pool:
        for tag in pool.map(network, rc.HISTORIES):
            print(tag, 'network reconstructed', flush=True)
    native = {}
    for tag in rc.HISTORIES:
        with np.load(OUT/f'{tag}_network.npz') as data:
            native[tag] = data['native']
            assert np.array_equal(np.argsort(data['area']), np.argsort(native[tag]))
    summary = {}
    for tag in rc.HISTORIES:
        start = match(native, tag)
        assert np.isclose(start.sum(), native[tag].sum(), rtol=1e-12)
        assert np.array_equal(np.argsort(start), np.argsort(native[tag]))
        np.save(OUT/f'{tag}_matched.npy', start)
        summary[tag] = dict(native=describe(native[tag]), matched=describe(start),
                            matched_file=rc.sha256_file(OUT/f'{tag}_matched.npy'),
                            network_file=rc.sha256_file(OUT/f'{tag}_network.npz'))
    for stat in ['mean', 'sd', 'min', 'max', 'runner_up', 'lead']:
        assert np.ptp([r['matched'][stat] for r in summary.values()]) < 1e-11
    save(OUT/'inputs.json', dict(histories=summary, pins=pins, preparation=rc.sha256_file(Path(__file__)),
                                 protocol=rc.sha256_file(HERE/'protocol.md'),
                                 parent_thresholds=rc.sha256_file(PRIOR/'thresholds.json')))
    print('Seven seed assignments validated', flush=True)


if __name__ == '__main__':
    main()
