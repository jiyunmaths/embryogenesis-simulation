"""Repeat the registered mode-ramp assay at a fixed, tighter solver tolerance.

The original files and failed run remain untouched. Linux fork is required so
that both worker processes inherit the explicitly installed tolerance wrapper.
"""
from __future__ import annotations

import argparse
import multiprocessing as mp
from pathlib import Path

from benchmarks.stage_response import identity_mode_ramp as original


ROOT = Path(__file__).resolve().parents[2]
PROTOCOL = ROOT / 'docs/identity_mode_ramp_refinement_protocol.json'
base_solve = original.solve_segments


def refined_solve(fun, jac, y0, method, t_end=400., rtol=1e-10, atol=1e-12):
    return base_solve(fun, jac, y0, method, t_end=t_end, rtol=rtol, atol=atol)


def main(output, workers):
    mp.set_start_method('fork', force=True)
    original.solve_segments = refined_solve
    original.PROTOCOL = PROTOCOL
    original.SOURCES = original.SOURCES + (Path(__file__).resolve(), PROTOCOL,
        ROOT / 'tests/test_identity_mode_ramp_refinement.py')
    original.main(output, workers)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', required=True)
    parser.add_argument('--workers', type=int, choices=(1, 2), default=2)
    args = parser.parse_args()
    main(args.output, args.workers)
