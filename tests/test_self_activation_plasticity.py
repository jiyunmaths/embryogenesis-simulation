import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from benchmarks.stage_response import receptor_split_plasticity as B
from benchmarks.stage_response import self_activation_plasticity as S

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope='module')
def ref():
    return B.reference_state()[0]


def test_arms_and_published_parameters():
    assert len(S.ARMS) == 9 and S.PUBLISHED in S.ARMS
    assert S.arm_parameters(S.PUBLISHED) == B.parameters()['parameters']
    p = S.arm_parameters('g0.7_n3')
    assert p['Kag2'] == pytest.approx(.55/.7) and p['vsn2'] == 3.
    assert S.make_cell('g0.7_n3', np.r_[1., 1.]).upper_bounds[1] == pytest.approx(.856+3.)


def test_published_arm_is_the_base_published_law(ref):
    rng = np.random.default_rng(1)
    for erk in (1., 0.):
        a, b = S.make_cell(S.PUBLISHED, ref, erk), B.make_cell('published', ref, erk)
        for _ in range(20):
            x, F = rng.uniform(0, 1.5, 4), rng.uniform(.01, .3)
            x[3] = rng.uniform(0, 1)
            assert np.array_equal(a.rhs(x, F), b.rhs(x, F))
            assert np.array_equal(a.jacobian(x, F), b.jacobian(x, F))


def test_install_routes_part_b_through_arms(monkeypatch, ref):
    monkeypatch.setattr(B, 'make_cell', B.make_cell)
    monkeypatch.setattr(B, 'VARIANTS', B.VARIANTS)
    S.install()
    tasks = B.part_b_tasks()
    assert len(tasks) == 720 and len(set(tasks)) == 720
    assert {t[0] for t in tasks} == set(S.ARMS)
    m = B.shared_model('g0.8_n2', ref)
    assert m.cell.parameters['vsn2'] == 2. and m.cell.parameters['Kag2'] == pytest.approx(.55/.8)


def test_uniform_map_finds_known_published_states(ref):
    # Known from receptor-split-plasticity-v1-corrected readouts: zero-source uniform coexpressing
    # state (0.960, 1.501) and the inhibited all-N-high state (G ~ 0, N 1.848).
    zero = S.uniform_map(S.PUBLISHED, ref, 'zero_source', starts=200)
    assert any(abs(e['state'][0]-.960) < 1e-3 and abs(e['state'][1]-1.501) < 1e-3
               and e['uniform_max_real'] < 0 and e['differing_max_real'] < 0 for e in zero)
    inh = S.uniform_map(S.PUBLISHED, ref, 'inhibited', starts=200)
    assert any(e['box'] == -1 and abs(e['state'][1]-1.848) < 1e-3 for e in inh)
    assert all(e['residual'] <= 1e-10 for e in zero+inh)


def test_erased_and_interpretation_rules():
    assert S.erased({'G': [1.]*16, 'N': [1.5]*16}) and not S.erased({'G': [1.]*15+[1.01], 'N': [1.5]*16})
    base = {'relaxation': {'G_high_start': 10, 'G_high_kept': 10, 'N_high_start': 10, 'N_high_kept': 10},
            'A': {'5': 0., '20': .5, '100': .5}, 'R_GN': {'5': None, '20': .8, '100': 1.},
            'p_GN': {'5': 0., '20': .5, '100': .5}, 'p_NG': {'5': 0., '20': 0., '100': 0.},
            'inhibit_longest_paths': [{'both_boxes': True, 'erased': False, 'recovered': False}]+
                                 [{'both_boxes': False, 'erased': True, 'recovered': False}]*3}
    out = S.interpret({'g0.7_n3': base, 'g1_n1': {**base, 'relaxation': {**base['relaxation'], 'G_high_kept': 4}}})
    assert out['g0.7_n3']['interp1_literature_direction'] and not out['g0.7_n3']['interp2_persistence_without_asymmetry']
    assert out['g0.7_n3']['interp3_regulative_recovery'] and not out['g1_n1']['interp3_regulative_recovery']
    assert out['g1_n1']['maintenance_failure_below_half'] and not out['g1_n1']['interp1_literature_direction']
    assert not out['interp4_no_arm_literature_direction']


@pytest.mark.skipif(not (S.REPLICATION/'cases.json').exists(), reason='replication source not available')
def test_replication_compares_all_80_published_paths(tmp_path, ref, monkeypatch):
    monkeypatch.setattr(B, 'VARIANTS', B.VARIANTS)
    monkeypatch.setattr(B, 'make_cell', B.make_cell)
    S.install()
    (tmp_path/'cases').mkdir()
    results = []
    for t in B.part_b_tasks():
        if t[0] != S.PUBLISHED:
            continue
        src = S.REPLICATION/'cases'/('-'.join(map(str, ('published',)+t[1:]))+'.npz')
        (tmp_path/'cases'/('-'.join(map(str, t))+'.npz')).symlink_to(src)
        results.append({'task': list(t)})
    rep = S.replication(tmp_path, ref, results)
    assert rep['compared'] == 80 and rep['max_normalized_difference'] == 0.


def test_refuses_without_protocol(tmp_path):
    if S.PROTOCOL.exists():
        return
    p = subprocess.run([sys.executable, '-m', 'benchmarks.stage_response.self_activation_plasticity',
                        '--output', str(tmp_path/'x')], cwd=ROOT, capture_output=True, text=True,
                       env={'PYTHONPATH': str(ROOT), 'PATH': '/usr/bin:/bin'})
    assert p.returncode != 0 and 'register' in (p.stdout+p.stderr) and not (tmp_path/'x').exists()
