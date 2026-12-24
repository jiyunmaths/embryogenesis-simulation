"""Centroid-load ramp-and-hold with planar contact-patch remapping (draft runner).

Identical to centroid-load-release-v1 (benchmarks.centroid_load_release, which
reuses benchmarks.load_release_relaxation.run_case) except that at the start
of each regular grid step, if the minimum patch triangle quality is below
TRIGGER, the interior patch vertices are remapped in the patch plane
(embryo.interface_remesh). The remap leaves energy, volumes, the centroid load
and the patch area unchanged; it changes the drag parameterization.

Remaps are not attempted inside near-release refinement, bisection or the
post-release partial step: those re-integrate from run_case's own state, so a
remap pending in that step is simply deferred to the next regular step.

Not registered; refuses to run without docs/centroid_remesh_release_protocol.json.
"""
import argparse
import json
from pathlib import Path

import numpy as np

import benchmarks.centroid_load_release as cr
import benchmarks.load_release_relaxation as base_run
from embryo.interface_remesh import PlanarPatchRemesher
from embryo.reporting import write_json

PROTOCOL = base_run.ROOT/'docs/centroid_remesh_release_protocol.json'
TRIGGER = .6


class RemeshingCentroidPath(cr.CentroidPath):
    grid_h = None
    trigger = TRIGGER
    log = []

    def __init__(self, plateau):
        super().__init__(plateau)
        self.remesher = PlanarPatchRemesher(self.x0, self.cells, self.patch)
        type(self).log = []

    def _on_grid(self, state, s):
        h = self.grid_h
        return h is not None and abs(s-h) < 1e-15 and abs(state['t']/h-round(state['t']/h)) < 1e-6

    def step(self, state, s):
        if self._on_grid(state, s):
            y, rep = self.remesher.apply_if_needed(state['x'], self.trigger)
            if rep is not None:
                rep.update(time=state['t'], bonded=state['bonded'])
                if rep['applied']:
                    g = state['g']
                    info = self.solve(y, g, state['t'], state['bonded'])
                    V0 = state['info']['volumes']
                    rep.update(energy_jump=float(info['energy']-state['info']['energy']),
                               load_jump=float(self.model.load_coordinate(y, g)-self.model.load_coordinate(state['x'], g)),
                               volume_relative_jump=float(np.max(np.abs(info['volumes']/V0-1))),
                               reaction_before=state['info']['reaction'], reaction_after=info['reaction'])
                    state = dict(state, x=y, info=info, mid=info, xm=y)
                type(self).log.append(rep)
        return super().step(state, s)


def wall_for(F):
    return 2400. if F <= 4 else 900.  # registered resources


def run(out, F, den, horizon=None):
    out = Path(out)
    if horizon is not None:
        base_run.HORIZON = float(horizon)
    base_run.WALL = wall_for(F)
    base_run.Path_ = RemeshingCentroidPath
    RemeshingCentroidPath.grid_h = 1/den
    r = base_run.run_case(out, F, den)
    log = RemeshingCentroidPath.log
    applied = [e for e in log if e.get('applied')]
    write_json(out/f"{r['label']}_remesh.json", dict(
        label=r['label'], trigger=RemeshingCentroidPath.trigger, attempts=len(log), applied=len(applied),
        max_abs_energy_jump=max((abs(e['energy_jump']) for e in applied), default=0.),
        max_abs_load_jump=max((abs(e['load_jump']) for e in applied), default=0.),
        max_volume_relative_jump=max((e['volume_relative_jump'] for e in applied), default=0.),
        max_abs_reaction_jump=max((abs(e['reaction_after']-e['reaction_before']) for e in applied), default=0.),
        events=log))
    return r, log


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', required=True)
    ap.add_argument('--loads', type=float, nargs='+', required=True)
    ap.add_argument('--dens', type=int, nargs='+', required=True)
    ap.add_argument('--horizon', type=float, required=True)
    a = ap.parse_args()
    if not PROTOCOL.exists():
        raise SystemExit('register docs/centroid_remesh_release_protocol.json before running')
    proto = json.loads(PROTOCOL.read_text())
    allowed = {(float(c['load']), int(d), float(c['horizon'])) for c in proto['cases'] for d in c['clocks']}
    for F in a.loads:
        for d in a.dens:
            if (F, d, a.horizon) not in allowed:
                raise SystemExit(f'(F={F}, den={d}, horizon={a.horizon}) is not registered')
    for F in a.loads:
        sub = Path(a.output)/('F'+f'{F:g}'.replace('.', 'p'))
        sub.mkdir(parents=True, exist_ok=True)
        for d in a.dens:
            if (sub/f'F{int(F)}_dt{d}.json').exists():
                raise FileExistsError('refusing to overwrite')
            r, log = run(sub, F, d, a.horizon)
            print(sub.name, r['label'], r['issue'], r['released'], r['end_time'],
                  'remaps', sum(1 for e in log if e.get('applied')), flush=True)


if __name__ == '__main__':
    main()
