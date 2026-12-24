"""Exploratory quality of one prescribed contact as its mesh disk collapses."""
from __future__ import annotations
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from embryo.curved_contact_fixture import four_cell_fixture, mesh_readout

ROOT = Path(__file__).resolve().parents[1]
INPUTS = [Path(__file__).resolve(), ROOT/'docs/curved_contact_collapse_probe.md',
          ROOT/'embryo/curved_contact_fixture.py']


def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def measure(n, delta):
    fixture = four_cell_fixture(2.-delta, control_separation=1.8, subdivisions=n)
    if fixture['status'] != 'resolved':
        return {'subdivisions': n, 'delta': delta, 'resolved': False}
    x = fixture['vertices']
    faces = np.vstack(fixture['cell_faces'])
    p = x[faces]
    edges = np.stack([np.sum((p[:, i]-p[:, (i+1)%3])**2, axis=1) for i in range(3)], axis=1)
    area = np.linalg.norm(np.cross(p[:, 1]-p[:, 0], p[:, 2]-p[:, 0]), axis=1)/2
    q = 4*math.sqrt(3)*area/edges.sum(axis=1)
    result = {'subdivisions': n, 'delta': delta, 'resolved': True,
              'contact_area': mesh_readout(fixture)['interface_areas'][(0, 1)],
              'minimum_quality': float(q.min()), 'minimum_area': float(area.min()),
              'minimum_edge': float(np.sqrt(edges.min()))}
    result['compared_to_existing_guards'] = {
        'quality': result['minimum_quality'] >= .05,
        'area': result['minimum_area'] >= 1e-10,
        'edge': result['minimum_edge'] >= 1e-8,
    }
    return result


def run(output):
    before = {str(p): digest(p) for p in INPUTS}
    values = [measure(n, 10.**(-k)) for n in (12, 24, 48) for k in range(1, 11)]
    after = {str(p): digest(p) for p in INPUTS}
    if before != after:
        raise RuntimeError('probe inputs changed during execution')
    out = {'post_panel_exploratory': True, 'scope': 'prescribed spherical caps; no mechanics or topology surgery',
           'input_hashes': before, 'evaluations': values}
    with Path(output).open('x') as stream:
        json.dump(out, stream, indent=2, allow_nan=False); stream.write('\n')
    print(f'Saved {len(values)} diagnostic states to {output}')


if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('--output', required=True)
    run(p.parse_args().output)
