"""Ramp-and-hold release test with the volume-centroid load (draft runner).

Reuses the registered load-release-relaxation-v1 machinery (midpoint step,
near-release triage, bisection, open phase, gates) unchanged except that the
load coordinate is q = zbar_0 - zbar_1 + g (embryo.centroid_load) and the step
work is F_mid * (exact delta q). Not registered; do not run before a protocol
is registered with its own pins and forecast.
"""
import argparse
from pathlib import Path

import numpy as np

import benchmarks.load_release_relaxation as base_run
import benchmarks.deformable_gap_midpoint as parent
from embryo.centroid_load import CentroidLoadGap
from embryo.fixed_iteration_retraction import retract_two_updates

PROTOCOL = base_run.ROOT/'docs/centroid_load_release_protocol.json'


def make_model():
    old, x, cells, patch, target = parent.make_model(16)
    base = old.model
    base.retract_volumes = lambda v: (retract_two_updates(base, v)[0], {})
    return CentroidLoadGap(base), x, cells, patch, target


class CentroidPath(base_run.Path_):
    def __init__(self, plateau):
        self.model, x0, self.cells, self.patch, self.target = make_model()
        self.base = self.model.model
        self.plateau = plateau
        self.x0 = x0

    def step(self, state, s):
        new = super().step(state, s)
        # replace the linear b:dx work with F_mid * exact delta of the geometric coordinate
        fm = base_run.force(state['t']+.5*s, self.plateau)
        dq = (self.model.load_coordinate(new['x'], new['g'])-self.model.load_coordinate(state['x'], state['g']))
        old_inc = new['work']-state['work']
        new['work'] = state['work']+fm*dq
        new['work_linear_increment_difference'] = float(fm*dq-old_inc)
        return new


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', required=True)
    ap.add_argument('--loads', type=float, nargs='+', required=True)
    ap.add_argument('--dens', type=int, nargs='+', default=[1024, 2048])
    a = ap.parse_args()
    if not PROTOCOL.exists():
        raise SystemExit('register docs/centroid_load_release_protocol.json before running')
    out = Path(a.output)
    out.mkdir(parents=True, exist_ok=True)
    base_run.Path_ = CentroidPath  # run_case constructs Path_(plateau)
    for F in a.loads:
        for d in a.dens:
            if (out/f'F{int(F)}_dt{d}.json').exists():
                raise FileExistsError('refusing to overwrite')
            r = base_run.run_case(out, F, d)
            print(r['label'], r['issue'], r['released'], r['end_time'], flush=True)


if __name__ == '__main__':
    main()
