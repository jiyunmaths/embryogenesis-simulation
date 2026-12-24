import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from benchmarks.stage_response import receptor_split_plasticity as B
from benchmarks.stage_response import self_activation_plasticity as S
from benchmarks.stage_response import ligand_rescaled_self_activation as L

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope='module')
def ref():
    return B.reference_state()[0]


@pytest.fixture
def installed(monkeypatch):
    for mod, names in ((B, ('make_cell', 'shared_model', 'VARIANTS')), (S, ('make_cell', 'ARMS'))):
        for n in names:
            monkeypatch.setattr(mod, n, getattr(mod, n))
    L.install()


def test_rescaling_rule():
    assert L.kaf_scale('g1_n3_L') == pytest.approx((.856+3.)/(.856+1.))
    assert L.kaf_scale('g1_n3') == 1.
    base = B.M.make_model(B.parameters(), 'shared', B.N)[0].ligand
    lig = L.arm_ligand('g0.7_n3_L', base)
    assert lig['Kaf'] == pytest.approx(5*L.kaf_scale('g0.7_n3_L')) and base['Kaf'] == 5.
    # a cell at the same fraction of its N range secretes what a published cell does
    p = lambda l, N: l['vsf']*N**l['z']/(l['Kaf']**l['z']+N**l['z'])
    for frac in (.3, .7, 1.):
        assert p(lig, frac*(.856+3.)) == pytest.approx(p(base, frac*(.856+1.)), rel=1e-12)


def test_replication_arm_is_the_v1_arm(ref):
    a, b = L.make_cell('g1_n3', ref), S.make_cell('g1_n3', ref)
    x, F = np.array([.5, 2., 1., .3]), .2
    assert np.array_equal(a.rhs(x, F), b.rhs(x, F)) and L.arm_parameters('g1_n3') == S.arm_parameters('g1_n3')


def test_install_routes_cell_and_ligand(installed, ref):
    tasks = B.part_b_tasks()
    assert len(tasks) == 320 and {t[0] for t in tasks} == set(L.ARMS)
    m = B.shared_model('g0.8_n3_L', ref, 0.)
    assert m.ligand['Kaf'] == pytest.approx(5*L.kaf_scale('g0.8_n3_L')) and m.cell.erk_scale == 0.
    y = np.r_[np.tile([.1, 3., 1., .2], B.N), .1]
    assert np.mean(m.production(y)) == pytest.approx(.6*3**4/((5*L.kaf_scale('g0.8_n3_L'))**4+3**4))
    m0 = B.shared_model('g1_n3', ref)
    assert m0.ligand['Kaf'] == 5. and B.M.make_model(B.parameters(), 'shared', B.N)[0].ligand['Kaf'] == 5.
    assert S.arm_scale('g1_n3_L', ref)[1] == pytest.approx(.856+3.)


def test_part_a_uses_arm_ligand(ref):
    # Design stage: rescaled zero-source all-N-high state at pool ~0.135 (unscaled ~0.87).
    eq = L.uniform_map('g1_n3_L', ref, 'zero_source', starts=200)
    assert any(e['box'] == -1 and abs(e['state'][4]-.135) < 2e-3 and e['uniform_max_real'] < 0 for e in eq)
    assert all(e['residual'] <= 1e-10 for e in eq)


@pytest.mark.skipif(not (L.V1/'cases.json').exists(), reason='v1 output not available')
def test_replication_function_on_v1_files(tmp_path, ref, installed):
    (tmp_path/'cases').mkdir()
    results = []
    for t in B.part_b_tasks():
        if t[0] == L.REPLICATE:
            name = '-'.join(map(str, t))+'.npz'
            (tmp_path/'cases'/name).symlink_to(L.V1/'cases'/name)
            results.append({'task': list(t)})
    rep = L.replication(tmp_path, ref, results)
    assert rep == {'compared': 80, 'max_normalized_difference': 0.}


def test_interpretation_requires_qualification_and_pool(installed):
    good = {'relaxation': {'G_high_start': 10, 'G_high_kept': 10, 'N_high_start': 10, 'N_high_kept': 10},
            'A': {'5': 1., '20': 1., '100': 1.}, 'R_GN': {'5': 1., '20': 1., '100': 1.},
            'p_GN': {'5': 1., '20': 1., '100': 1.}, 'p_NG': {'5': 0., '20': 0., '100': 0.},
            'inhibit_longest_paths': [{'both_boxes': False, 'erased': True, 'recovered': False}]*4}
    metrics = {a: good for a in L.ARMS}
    gates = {a: {'qualified': a != 'g0.7_n3_L'} for a in L.ARMS}
    pool = {'published_reference': .07, 'g0.7_n3_L': .1, 'g0.8_n3_L': .1, 'g1_n3_L': .5, 'g1_n3': .46}
    out = L.interpret(metrics, gates, pool)
    assert out['interp1_self_activation_not_ligand'] == ['g0.8_n3_L']  # g0.7 unqualified, g1 pool ratio > 2
    assert out['interp4_p_GN_5_in_interp1_arms'] == {'g0.8_n3_L': 1.}
    assert not out['interp2_maintenance_needed_ligand'] and out['interp3_direction_needed_ligand'] == []


def test_refuses_without_protocol(tmp_path):
    if L.PROTOCOL.exists():
        return
    p = subprocess.run([sys.executable, '-m', 'benchmarks.stage_response.ligand_rescaled_self_activation',
                        '--output', str(tmp_path/'x')], cwd=ROOT, capture_output=True, text=True,
                       env={'PYTHONPATH': str(ROOT), 'PATH': '/usr/bin:/bin'})
    assert p.returncode != 0 and 'register' in (p.stdout+p.stderr) and not (tmp_path/'x').exists()
