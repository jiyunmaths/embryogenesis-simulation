"""Small-load resting-state test with the volume-centroid load (centroid-small-load-v1).

Same model, integrator, event policy and gates as centroid-load-release-v1
(benchmarks.centroid_load_release / benchmarks.load_release_relaxation),
with a longer horizon (32) and coarser clocks (1/512, 1/1024). Each plateau
load is written to its own subdirectory because the shared run_case labels
files with int(F). Refuses to run without docs/centroid_small_load_protocol.json.
"""
import argparse
from pathlib import Path

import benchmarks.centroid_load_release as cr
import benchmarks.load_release_relaxation as base_run

PROTOCOL = base_run.ROOT/'docs/centroid_small_load_protocol.json'
LOADS = (0.0, 0.5, 1.0, 2.0, 4.0)
DENS = (512, 1024)
HORIZON = 32.0
WALL = 2400.0


def configure():
    base_run.HORIZON = HORIZON
    base_run.WALL = WALL
    base_run.Path_ = cr.CentroidPath  # run_case constructs Path_(plateau)


def load_dir(out, F):
    return Path(out)/('F'+f'{F:g}'.replace('.', 'p'))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', required=True)
    ap.add_argument('--loads', type=float, nargs='+', required=True)
    ap.add_argument('--dens', type=int, nargs='+', default=list(DENS))
    a = ap.parse_args()
    if not PROTOCOL.exists():
        raise SystemExit('register docs/centroid_small_load_protocol.json before running')
    if any(F not in LOADS for F in a.loads) or any(d not in DENS for d in a.dens):
        raise SystemExit(f'only registered loads {LOADS} and clocks {DENS}')
    configure()
    for F in a.loads:
        sub = load_dir(a.output, F)
        sub.mkdir(parents=True, exist_ok=True)
        for d in a.dens:
            if (sub/f'F{int(F)}_dt{d}.json').exists():
                raise FileExistsError('refusing to overwrite')
            r = base_run.run_case(sub, F, d)
            print(sub.name, r['label'], r['issue'], r['released'], r['end_time'], flush=True)


if __name__ == '__main__':
    main()
