import hashlib
import importlib
import json
from pathlib import Path

import pytest


sim = importlib.import_module('archive.study-reviews.2026-12-03-junction-opening.simulate')
RIGID = (sim.Case('rigid'), 48, 'BDF')


def test_reuse_requires_current_physics_and_solver(tmp_path, monkeypatch):
    def run_once():
        rows, computed = sim.run_panel(tmp_path, [RIGID], workers=1)
        return rows[0]['export25_pL'], computed

    original, computed = run_once()
    assert computed == 1
    path = sim.result_path(tmp_path, RIGID)
    modified = path.stat().st_mtime_ns
    assert run_once() == (original, 0)
    assert path.stat().st_mtime_ns == modified

    monkeypatch.setattr(sim, 'MU', 10 * sim.MU)
    viscous, computed = run_once()
    assert computed == 1
    assert viscous == pytest.approx(original / 10)
    assert run_once() == (viscous, 0)
    inputs = json.loads(path.read_text())['cache']['inputs']
    assert inputs['physics']['viscosity'] == sim.MU
    assert inputs['solver_sha256'] == hashlib.sha256(Path(sim.__file__).read_bytes()).hexdigest()

    monkeypatch.setattr(sim, 'SOLVER_SHA256', '0' * 64)
    assert run_once() == (viscous, 1)
    assert run_once() == (viscous, 0)


def test_mismatched_legacy_or_damaged_rows_are_recomputed_individually(tmp_path):
    tasks = [RIGID, (sim.Case('rigid', load=10), 48, 'BDF'),
             (RIGID[0], 96, 'BDF'), (RIGID[0], 48, 'Radau')]
    expected, computed = sim.run_panel(tmp_path, tasks, workers=2)
    assert computed == len(tasks)
    paths = [sim.result_path(tmp_path, task) for task in tasks]
    intact = paths[0].read_text()
    for wrong_path in paths[1:]:
        wrong_path.write_text(intact)
    assert sim.run_panel(tmp_path, tasks, workers=2) == (expected, 3)

    paths[0].write_text(json.dumps(expected[0]))  # original format, without provenance
    paths[1].write_text('{"case":')
    damaged = json.loads(paths[2].read_text())
    damaged['export25_pL'] *= 10
    paths[2].write_text(json.dumps(damaged))
    assert sim.run_panel(tmp_path, tasks, workers=2) == (expected, 3)
    assert sim.run_panel(tmp_path, tasks, workers=2) == (expected, 0)
