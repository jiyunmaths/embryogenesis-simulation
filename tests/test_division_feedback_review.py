"""Protect the reporting recovery and independent family calculation."""
import importlib.util
import json
from pathlib import Path
import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('feedback_report_review',
    REPO/'archive/study-reviews/2026-11-06-division-feedback/review.py')
M = importlib.util.module_from_spec(spec); spec.loader.exec_module(M)


def test_numpy_gate_values_round_trip_without_changing_failure_or_small_errors(tmp_path):
    path = tmp_path/'report.json'
    M.write(path, {'pass': np.bool_(True), 'fail': np.bool_(False),
        'errors': (np.float64(1e-16), np.int64(32))})
    assert json.loads(path.read_text()) == {'pass': True, 'fail': False, 'errors': [1e-16, 32]}
    with pytest.raises(FileExistsError): M.write(path, {'pass': True})


def test_grouped_measurement_preserves_maternal_sister_exclusion():
    addresses = [format(i, '05b') for i in range(32)]
    entry = dict(addresses=addresses, parents=[i//2 for i in range(32)])
    n = np.exp(np.linspace(-1, 1, 32)); graph = np.ones((32, 32))-np.eye(32)
    base = dict(addresses=addresses, volumes=[1.]*32, conductance=graph,
        paths={'2': {'concentrations': [[n, n, n]]}})
    wave = dict(addresses=[a+b for a in addresses for b in '01'], volumes=[.25, .75]*32,
        conductance=np.kron(graph, np.ones((2, 2))/4),
        paths={'2': {'concentrations': [[np.repeat(n, 2)*np.tile([.4, 1.2], 32)]*3]}})
    # Unequal daughter concentrations/volumes retain the same family means.
    assert M.family_value(wave, entry) == pytest.approx(M.family_value(base, entry), abs=1e-14)
    assert M.family_value(base, entry, np.ones(32)) is None
    # A change confined to excluded original sister-family edges has no effect.
    for i in range(0, 32, 2): graph[i, i+1] = graph[i+1, i] = 100.
    assert M.family_value(wave, entry) == pytest.approx(M.family_value(base, entry), abs=1e-14)
