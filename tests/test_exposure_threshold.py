import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from benchmarks.stage_response import receptor_split_plasticity as B
from benchmarks.stage_response import self_activation_plasticity as S
from benchmarks.stage_response import ligand_rescaled_self_activation as L
from benchmarks.stage_response import exposure_threshold as E

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope='module')
def ref():
    return B.reference_state()[0]


@pytest.fixture
def installed(monkeypatch):
    for mod, names in ((B, ('make_cell', 'shared_model', 'VARIANTS', 'integrate')), (S, ('make_cell', 'ARMS'))):
        for n in names:
            monkeypatch.setattr(mod, n, getattr(mod, n))
    E.install()


def test_base_sampling_skips_short_segments_and_fix_does_not():
    # The trap: base samples never reach t1 for segments shorter than STEP.
    assert np.arange(600, 600.5+1e-9, B.STEP)[-1] == 600.
    fixed = lambda t0, t1: np.r_[np.arange(t0, t1-1e-9, B.STEP), t1]
    assert fixed(600, 600.5)[-1] == 600.5
    for t0, t1 in ((0., 600.), (600., 1300.), (600., 605.), (605., 1205.), (700., 1300.)):
        assert np.array_equal(fixed(t0, t1), np.arange(t0, t1+1e-9, B.STEP))


def test_half_unit_inhibition_moves_the_state(installed, ref):
    y0 = B.parent_state('alternating_plus', 'BDF')
    t, Y = E.integrate(B.shared_model(E.ARM, ref, 0.), y0, 0., .5, 'BDF')
    assert t[-1] == .5 and np.max(np.abs(Y[-1][:4*B.N]-y0[:4*B.N])) > 1e-3


def test_grid_tasks():
    tasks = E.grid_tasks()
    assert len(tasks) == 120 and len(set(tasks)) == 120
    assert {t[2] for t in tasks} == {'sham', 'inhibit', 'inhibit_s0.5', 'inhibit_s0.25'}
    assert E.ERK == {'inhibit': 0., 'inhibit_s0.5': .5, 'inhibit_s0.25': .25}
    names = {'-'.join(map(str, t)) for t in tasks}
    assert 'g1_n3_L-alternating_plus-inhibit-5-BDF' in names and 'g1_n3_L-long_minus-sham-0-Radau' in names


def test_install_routes_arm_and_partial_scale(installed, ref):
    m = B.shared_model(E.ARM, ref, .5)
    assert m.cell.erk_scale == .5 and m.ligand['Kaf'] == pytest.approx(5*L.kaf_scale(E.ARM))
    assert B.integrate is E.integrate and list(B.VARIANTS) == [E.ARM]


def test_bracket_rule():
    assert E.bracket({.25: 0., .5: 0., 1: 1., 2: 1.}) == {'lo': .5, 'hi': 1, 'monotone': True}
    assert E.bracket({.25: 1., .5: 1.}) == {'lo': None, 'hi': .25, 'monotone': True}
    assert E.bracket({.25: 0., 5: 0.}) == {'lo': 5, 'hi': None, 'monotone': True}
    assert E.bracket({.25: 0., .5: 1., 1: 0., 2: 1.})['monotone'] is False


def test_interpretation_on_synthetic_report():
    ps = {f'inhibit-{d}': {p: {'c': 1., 'p': float(d >= (1 if p.startswith('alt') else 3)), 'tail_box_constant': True}
                           for p in B.PROFILES} for d in E.COMPLETE}
    pooled = {f'{c}-{d}': {'c': 0., 'p': 0.} for c in E.PARTIAL for d in E.PARTIAL_DURATIONS}
    pb = {p: E.bracket({d: ps[f'inhibit-{d}'][p]['p'] for d in E.COMPLETE}) for p in B.PROFILES}
    out = E.interpret({'grid_brackets': pb, 'refined_brackets': pb, 'per_start': ps, 'pooled': pooled})
    assert out['interp1_finite_minimum_exposure'] and not out['interp2_no_threshold_within_grid']
    assert out['interp3_composition_dependent_threshold']  # alternating (.5, 1) vs long (2, 3)
    assert out['interp4_partial_inhibition']['inhibit_s0.5']['never_converts']
    assert 'inhibit-0.25' in out['interp5_reversion'] and out['all_or_none_every_start_every_d']


@pytest.mark.skipif(not (E.REPLICATION/'cases.json').exists(), reason='replication source not available')
def test_replication_function_on_ligand_rescaled_files(tmp_path, ref, installed):
    (tmp_path/'cases').mkdir()
    results = []
    for t in E.grid_tasks():
        if t[2] == 'sham' or (t[2] == 'inhibit' and t[3] == 5):
            name = '-'.join(map(str, t))+'.npz'
            (tmp_path/'cases'/name).symlink_to(E.REPLICATION/'cases'/name)
            results.append({'task': list(t)})
    assert E.replication(tmp_path, ref, results) == {'compared': 16, 'max_normalized_difference': 0.}


def test_refuses_without_protocol(tmp_path):
    if E.PROTOCOL.exists():
        return
    p = subprocess.run([sys.executable, '-m', 'benchmarks.stage_response.exposure_threshold',
                        '--output', str(tmp_path/'x')], cwd=ROOT, capture_output=True, text=True,
                       env={'PYTHONPATH': str(ROOT), 'PATH': '/usr/bin:/bin'})
    assert p.returncode != 0 and 'register' in (p.stdout+p.stderr) and not (tmp_path/'x').exists()
