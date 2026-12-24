import json
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import linear_sum_assignment

from embryo import identity_mode_ramp as M

PARENT = json.loads((Path(__file__).parents[1]/'docs/fresh_identity_protocol.json').read_text())


def test_external_source_integral_and_piecewise_continuity():
    for t in (0., 10., 100., 150., 200., 250., 300., 350.):
        assert M.source(t, False) == M.source_integral(t, False) == 0.
    assert M.source_integral(400, True) == pytest.approx(.3)
    for t in (25., 125., 250., 350.):
        h = 1e-3
        numerical = (M.source_integral(t+h, True)-M.source_integral(t-h, True))/(2*h)
        assert numerical == pytest.approx(M.source(t, True), abs=1e-11)


def test_zero_source_equal_root_and_exact_budget():
    model, graph = M.make_model(PARENT, 'ring')
    y = M.initial(PARENT, 'ring', 'uniform')
    f, _ = M.functions(model, graph, 'ring', False)
    assert np.max(abs(f(0, y)[:model.n_variables])) < 1e-12
    for t in (50., 150., 250.):
        driven, _ = M.functions(model, graph, 'ring', True)
        d = driven(t, y)-f(t, y)
        assert np.all(d[64:80] == M.source(t, True))
        assert np.count_nonzero(d[:64]) == 0
        assert np.all(d[-2:] == 0)


def test_ring_mode_spectrum_matches_full_population_jacobian():
    n=16
    local, graph = M.make_model(PARENT, 'ring', n)
    single, _ = M.make_model(PARENT, 'shared', 1)
    y = M.initial(PARENT, 'ring', 'uniform')
    J = local.jacobian(0, y[:local.n_variables], graph)
    x = np.asarray(PARENT['initial_cell']); F = PARENT['common_signal']
    union = []
    for k in range(n):
        lam=2*.0825*(1-np.cos(2*np.pi*k/n))
        union.extend(np.linalg.eigvals(M.blocks(single, x, F, lam)[0]))
    full = np.linalg.eigvals(J)
    ii,jj = linear_sum_assignment(abs(np.asarray(union)[:,None]-full[None,:]))
    assert np.max(abs(np.asarray(union)[ii]-full[jj])) < 1e-10


def test_shared_transverse_modes_have_no_independent_ligand():
    n=16
    shared, _ = M.make_model(PARENT, 'shared', n)
    single, _ = M.make_model(PARENT, 'shared', 1)
    y = M.initial(PARENT, 'shared', 'uniform')
    full = np.linalg.eigvals(shared.jacobian(0, y[:shared.n_variables]))
    x=np.asarray(PARENT['initial_cell']);F=PARENT['common_signal']
    uniform, transverse = M.blocks(single, x, F)
    union=np.r_[np.linalg.eigvals(uniform),np.tile(np.linalg.eigvals(transverse),n-1)]
    ii,jj=linear_sum_assignment(abs(union[:,None]-full[None,:]))
    assert np.max(abs(union[ii]-full[jj])) < 1e-10


def test_profiles_are_balanced_except_common():
    for name in ('alternating_plus','alternating_minus','long_plus','long_minus'):
        assert abs(M.profile(name).sum()) < 1e-14
        assert np.max(abs(M.profile(name))) == 1.
    assert np.all(M.profile('uniform') == 0.)
    assert np.all(M.profile('common') == 1.)
    with pytest.raises(ValueError): M.profile('invalid')
