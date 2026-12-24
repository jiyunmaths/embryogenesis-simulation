"""POST HOC to blastocyst-identity-step-convergence-v1 (not part of the registered study).

Question: are the cells whose inner/outer status differs between steps cells with a tiny exposed face
(a threshold artefact of `walls <= 1e-7`) or real rearrangements?  Reruns the two finest steps for the five
histories with the same settings, additionally saving each cell's exposed (wall) area and total area at
every stage, and checks that labels and inner flags reproduce the registered runs.
"""
import json, sys, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, '.')
from benchmarks import blastocyst_identity_step_convergence as study

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-identity-step-convergence-v1')
POST = OUT/'posthoc_exposed_area'


def task(job):
    from embryo import live_cavity as lc
    original = lc.marker_readout

    def readout(net, amounts, fit, addresses):
        out = original(net, amounts, fit, addresses)
        n = len(addresses)
        walls = np.asarray(fit['walls'][:n], float)
        out['walls'] = walls.tolist()
        out['total_area'] = (walls+np.asarray(fit['areas'])[:n, :n].sum(axis=1)).tolist()
        return out
    lc.marker_readout = readout
    begin = time.monotonic()
    result = study.simulate(job)
    snaps = {round(s['t'], 9): s for s in result['snapshots']}
    keep = {f'{t:g}': {k: snaps[t][k] for k in ('addresses', 'labels', 'inner', 'walls', 'total_area')}
            for t in study.STAGES if t in snaps}
    (POST/f'{study.name(job)}.json').write_text(json.dumps(dict(stages=keep, wall=time.monotonic()-begin)))
    return study.name(job)


if __name__ == '__main__':
    POST.mkdir(exist_ok=True)
    if sys.argv[1:] == ['finer']:
        # Second post hoc step (user: "Yes, run it"): histories 1313 and 1314 at step 0.015625.
        # Forecast written before the run: P(at most one cell's inner status differs from step 0.03125,
        # in both histories) = 0.30; P(labels at t = 18 identical to step 0.03125 in both) = 0.85.
        jobs = [dict(seed=s, dt=.015625, clock='default') for s in (1313, 1314)]
    else:
        jobs = [dict(seed=s, dt=d, clock='default') for d in (.03125, .0625) for s in study.SEEDS]
    with ProcessPoolExecutor(10) as pool:
        for done in pool.map(task, jobs):
            print('done', done, flush=True)
