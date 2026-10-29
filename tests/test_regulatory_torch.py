import numpy as np
import pytest
import torch
from scipy.integrate import solve_ivp
from scipy.linalg import expm

from embryo.extracellular_amount import AmountRegulatoryNetwork
from embryo.regulatory_torch import TorchAmountNetwork, OnlineRegulatoryState, division_transfer


CONFIG = dict(eta=.1, theta=.5, alpha=10., K=.9, tau_g=.1, tau_f=.1, length_squared=.4531189267839659)
tensor = lambda x: torch.as_tensor(x, dtype=torch.float64)


def models(config=None):
    c = CONFIG if config is None else config
    v = np.array([1., 1.4]); g = np.array([[0., .02], [.02, 0.]])
    q = c['eta']*v; u = (1-c['theta'])*q
    cpu = AmountRegulatoryNetwork(v, c['eta']*v, g, np.arange(2), q, u,
        c['theta'], c['length_squared'], **{k:c[k] for k in ('alpha', 'K', 'tau_g', 'tau_f')})
    gpu = TorchAmountNetwork(*map(tensor, (v, g, q, u)), c)
    return cpu, gpu


def test_batched_amount_rhs_matches_independent_numpy_kernel():
    cpu, model = models()
    y = np.array([[[2., 7.], [.8, .1], [3., 8.]], [[.3, 9.], [2., .03], [1., 5.]]])
    a = tensor(y)*model.scale
    rhs, budgets = model.rhs_and_budget(a)
    for i in range(2):
        np.testing.assert_allclose(rhs[i].numpy().ravel(), cpu.rhs(a[i].numpy().ravel()), rtol=1e-14, atol=1e-14)
        np.testing.assert_allclose(rhs[i, 2].sum(), budgets[i, 0]-budgets[i, 1]-budgets[i, 2], atol=1e-14)


def test_compensated_rk2_converges_to_radau_and_accounts_for_ligand():
    cpu, model = models(); initial = tensor([[[2., 7.], [.8, .1], [3., 8.]]])*model.scale
    ref = solve_ivp(lambda t,a:cpu.rhs(a), (0, .4), initial.numpy().ravel(),
                    method='Radau', jac=lambda t,a:cpu.jacobian(a), rtol=1e-12, atol=1e-14).y[:, -1]
    errors = []
    for h in [.01, .005, .0025]:
        a = initial.clone(); correction = torch.zeros_like(a); budget = torch.zeros((1, 3), dtype=torch.float64)
        for _ in range(round(.4/h)):
            a, correction, b, _ = model.advance(a, correction, h); budget += b
        errors.append(float(np.max(abs(np.log(a.numpy().ravel()/ref)))))
        residual = a[:, 2].sum()-initial[:, 2].sum()-budget[0, 0]+budget[0, 1]+budget[0, 2]
        assert abs(float(residual)) < 1e-12
    assert errors[-1] < .001
    assert all(3.5 < x/y < 4.5 for x, y in zip(errors[:-1], errors[1:]))


def test_closed_exchange_matches_matrix_exponential_and_preserves_ligand():
    c = dict(CONFIG, theta=0.)
    v = tensor([1., 2., .5]); g = tensor([[0., .1, .02], [.1, 0., .03], [.02, .03, 0.]])
    model = TorchAmountNetwork(v, g, torch.zeros_like(v), torch.zeros_like(v), c)
    a = tensor([[[2., 7., 1.], [.8, .1, .2], [.3, 1.6, .8]]]); first = a.clone()
    e = torch.zeros_like(a)
    for _ in range(100): a, e, _, _ = model.advance(a, e, .001)
    generator = -c['length_squared']*model.laplacian.numpy()/model.E.numpy()[None, :]/c['tau_f']
    expected = expm(.1*generator)@first[0, 2].numpy()
    np.testing.assert_allclose(a[0, 2], expected, rtol=3e-5, atol=1e-8)
    assert abs(float(a[0, 2].sum()-first[0, 2].sum())) < 1e-14


def test_online_birth_uses_only_realized_map_and_keeps_capacities_amounts():
    _, m = models()
    y = tensor([[[2., 7.], [.8, .1], [3., 8.]]])
    r = OnlineRegulatoryState(0., [10, 11], m.v, m.g, y, CONFIG)
    r.advance_to(.01, m.v*1.01, m.g*.99)
    event = dict(time=.01, parent=10, ids_before=[10, 11], ids_after=[11, 20, 21],
                 children=[20, 21], actual_fraction=.3)
    T = division_transfer(event, 'cpu'); v = T@r.v
    before = {k:a.clone() for k,a in r.amounts.items()}; q, u = r.q.clone(), r.u.clone()
    r.divide(event, v, tensor([[0., .01, .01], [.01, 0., .005], [.01, .005, 0.]]))
    for k in (1, 2):
        np.testing.assert_allclose(r.amounts[k].sum(-1), before[k].sum(-1), atol=1e-14)
        np.testing.assert_allclose(r.concentrations(k)[..., 1], r.concentrations(k)[..., 2], atol=1e-14)
    np.testing.assert_allclose(r.q.sum(), q.sum(), atol=1e-14)
    np.testing.assert_allclose(r.u.sum(), u.sum(), atol=1e-14)
    assert r.max_event_error < 1e-14 and r.max_birth_log < 1e-14
    r.advance_to(.02, v*1.001, r.g)
    assert r.max_budget_error < 1e-12
    with pytest.raises(ValueError): r.advance_to(.01, v, r.g)
    with pytest.raises(ValueError): r.divide(event, v, r.g)


def test_invalid_geometry_and_nonconservative_division_are_rejected():
    _, m = models()
    with pytest.raises(ValueError): TorchAmountNetwork(m.v, -m.g, m.q, m.u, CONFIG)
    with pytest.raises(ValueError): division_transfer(dict(parent=0, ids_before=[0, 1],
        ids_after=[2, 3], children=[2, 3], actual_fraction=.5), 'cpu')
    with pytest.raises(ValueError): m.advance(torch.ones((1, 3, 2)), torch.zeros((1, 3, 2)), .01)
