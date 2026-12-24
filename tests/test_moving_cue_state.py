"""Independent finite-stock equations, exact restart and conservative births."""
import copy
import json

import numpy as np
import pytest
import torch
from scipy.integrate import solve_ivp

from embryo.moving_cue_state import (MovingCueState, pack_cue_regulation,
                                     unpack_cue_regulation, CUE_ARRAYS)
from embryo.regulatory_checkpoint import pack_regulation, unpack_regulation
from embryo.regulatory_torch import OnlineRegulatoryState, division_transfer


C = dict(eta=.1, theta=.5, alpha=10., K=.9, tau_g=.1, tau_f=.1,
         length_squared=.4531189267839659)
SPEC = dict(onset=0., withdrawal=.03, reservoir_capacity_ratio=1000.,
            reservoir_concentration=8., exchange_rate=200., delivery_start=.01)
tensor = lambda a: torch.tensor(a, dtype=torch.float64)


def native(time=0., batch=1):
    v = tensor([1., 1.4]); g = tensor([[0., .02], [.02, 0.]])
    y = tensor([[[2., 8.], [.7, .1], [3., 6.]]]).repeat(batch, 1, 1)
    return OnlineRegulatoryState(time, [10, 11], v, g, y, C)


def equal(a, b):
    da, db = pack_cue_regulation(a), pack_cue_regulation(b)
    assert set(da) == set(db)
    for key in da:
        np.testing.assert_array_equal(da[key], db[key], err_msg=key)


def reference(r, times, moving=False):
    """Independent NumPy amount equations, with prescribed continuous geometry."""
    v0, g0, q, u = (getattr(r, key).numpy().copy() for key in ('v', 'g', 'q', 'u'))
    n = len(v0); capacity = r.reservoir_capacity
    initial = np.r_[r.amounts[1][0].numpy().ravel(), r.budgets[1][0].numpy(),
                    r.reservoir[1][0].item(), r.transfers[1][0].item()]

    def geometry(t):
        return (v0*(1+.2*t), g0*(1-.1*t)) if moving else (v0, g0)

    def rhs(connected):
        def rate(t, state):
            v, g = geometry(t); E = C['eta']*v
            N, G, F = state[:3*n].reshape(3, n)/np.array([v, v, E])
            production = q*N/C['tau_f']
            bulk = C['theta']*E*F/C['tau_f']
            uptake = u*F/C['tau_f']
            flux = SPEC['exchange_rate']*E*(state[-2]/capacity-F) if connected else np.zeros(n)
            dn = v*(C['alpha']/(1+(F*G/C['K']**2)**2)-N)
            dg = v*(F/(1+N*N)-G)/C['tau_g']
            lap = np.diag(g.sum(1))-g
            df = production-bulk-uptake-C['length_squared']*(lap@F)/C['tau_f']+flux
            return np.r_[dn, dg, df, production.sum(), bulk.sum(), uptake.sum(), -flux.sum(), flux.sum()]
        return rate

    state = initial.copy(); result = []
    for start, end, connected in ((0., SPEC['withdrawal'], True), (SPEC['withdrawal'], times[-1], False)):
        sol = solve_ivp(rhs(connected), (start, end), state, method='Radau',
                        rtol=2e-12, atol=2e-14, max_step=.001, dense_output=True)
        assert sol.success
        mask = (times >= start) & (times <= end) if start == 0 else (times > start) & (times <= end)
        result.append(sol.sol(times[mask]).T)
        state = sol.y[:, -1].copy()
    return np.concatenate(result), geometry


@pytest.mark.parametrize('moving', [False, True])
def test_frozen_and_prescribed_moving_geometry_converge_to_independent_radau(moving):
    seed = MovingCueState.attach(native(), SPEC)
    times = np.linspace(0., .06, 301)
    expected, geometry = reference(seed, times, moving)
    errors = []
    for dt in (.0004, .0002):
        r = MovingCueState.attach(native(), SPEC)
        for time in np.linspace(dt, .06, round(.06/dt)):
            v, g = geometry(time)
            r.advance_to(time, tensor(v), tensor(g))
        actual = np.r_[r.amounts[2][0].numpy().ravel(), r.budgets[2][0].numpy(),
                       r.reservoir[2][0].item(), r.transfers[2][0].item()]
        errors.append(np.max(abs(actual-expected[-1])/np.maximum(1., abs(expected[-1]))))
        assert r.max_budget_error < 1e-12
        assert r.max_tissue_budget_error < 1e-12
        assert r.max_reservoir_budget_error < 1e-12
        assert r.max_total_budget_error < 1e-12
        assert all(bool((x > 0).all()) for x in r.amounts.values())
        assert all(bool((x > 0).all()) for x in r.reservoir.values())
        assert r.reservoir[2][0] < r.initial_reservoir[2][0]
        assert r.delivery[2]['delivery_stage_samples'] > 0
        assert r.delivery[2]['postwithdraw_stage_samples'] > 0
    assert errors[-1] < 1e-5
    assert 3.5 < errors[0]/errors[1] < 4.5


def test_attachment_preserves_all_native_arrays_budgets_events_and_corrections():
    p = native(); p.advance_to(.001, p.v*1.001, p.g*.99)
    before = pack_regulation(p)
    r = MovingCueState.attach(p, dict(SPEC, onset=.001))
    after = pack_regulation(r)
    for key in before:
        np.testing.assert_array_equal(before[key], after[key])
    # Attachment makes an independent experiment without mutating its source.
    r.advance_to(.002, r.v, r.g)
    for key, value in before.items():
        np.testing.assert_array_equal(pack_regulation(p)[key], value)


def test_disconnected_sham_is_bitwise_native_including_retained_corrections():
    parent = native(batch=2)
    sham = MovingCueState.attach(parent, SPEC, case='sham')
    for time in np.linspace(.001, .06, 60):
        v, g = parent.v*1.0001, parent.g*.9999
        parent.advance_to(time, v, g)
        sham.advance_to(time, v, g)
    for key, value in pack_regulation(parent).items():
        np.testing.assert_array_equal(pack_regulation(sham)[key], value, err_msg=key)
    for parts in (1, 2):
        assert torch.equal(sham.reservoir[parts], sham.initial_reservoir[parts])
        assert not bool(sham.transfers[parts].any())
    unpack_cue_regulation(pack_cue_regulation(sham), 'cpu')


def test_withdrawal_has_no_reset_and_disconnects_both_reservoir_paths():
    r = MovingCueState.attach(native(), SPEC)
    r.advance_to(.03, r.v, r.g)
    before = pack_cue_regulation(r)
    r.advance_to(.03, r.v, r.g)
    for key in ('reg_amounts_1', 'reg_amounts_2', 'reg_corrections_1', 'reg_corrections_2'):
        np.testing.assert_array_equal(before[key], pack_cue_regulation(r)[key])
    stock = {key: {p: getattr(r, key)[p].clone() for p in (1, 2)} for key in CUE_ARRAYS}
    r.advance_to(.04, r.v, r.g)
    for key, paths in stock.items():
        for p, value in paths.items():
            assert torch.equal(getattr(r, key)[p], value)
    assert not torch.equal(r.amounts[2], tensor(before['reg_amounts_2']))
    with pytest.raises(ValueError, match='straddles'):
        MovingCueState.attach(native(), SPEC).advance_to(.04, r.v, r.g)


def test_birth_transfers_native_amounts_capacities_corrections_without_reservoir_duplication():
    r = MovingCueState.attach(native(batch=2), SPEC)
    r.advance_to(.01, r.v, r.g)
    before = pack_cue_regulation(r)
    event = dict(time=.01, parent=10, ids_before=[10, 11], ids_after=[11, 20, 21],
                 children=[20, 21], actual_fraction=.3)
    T = division_transfer(event, 'cpu')
    v = T@r.v; g = tensor([[0., .02, .01], [.02, 0., .005], [.01, .005, 0.]])
    r.divide(event, v, g)
    after = pack_cue_regulation(r)
    for key in CUE_ARRAYS:
        for p in (1, 2):
            np.testing.assert_array_equal(before[f'cue_{key}_{p}'], after[f'cue_{key}_{p}'])
    for key in ('q', 'u'):
        np.testing.assert_array_equal(after['reg_'+key], T.numpy()@before['reg_'+key])
    for key in ('amounts', 'corrections'):
        for p in (1, 2):
            np.testing.assert_array_equal(after[f'reg_{key}_{p}'], before[f'reg_{key}_{p}']@T.numpy().T)
    assert r.max_birth_log < 1e-14
    assert r.max_event_error < 1e-14
    r.advance_to(.02, v*1.001, g*.99)
    assert r.max_budget_error < 1e-12


def test_checkpoint_roundtrip_before_after_withdrawal_and_birth_is_exact():
    a = MovingCueState.attach(native(batch=2), SPEC)
    a.advance_to(.01, a.v*1.001, a.g*.99)
    b = unpack_cue_regulation(pack_cue_regulation(a), 'cpu')
    equal(a, b)
    assert bool(a.reservoir_corrections[2].any())
    assert bool(a.transfer_corrections[2].any())
    assert bool(a.corrections[2].any())
    event = dict(time=.01, parent=10, ids_before=[10, 11], ids_after=[11, 20, 21],
                 children=[20, 21], actual_fraction=.3)
    T = division_transfer(event, 'cpu'); v = T@a.v
    g = tensor([[0., .02, .01], [.02, 0., .005], [.01, .005, 0.]])
    for r in (a, b):
        r.divide(event, v, g)
        r.advance_to(.03, v*1.002, g*.99)
        r.advance_to(.05, v*1.003, g*.98)
    equal(a, b)
    c = unpack_cue_regulation(pack_cue_regulation(a), 'cpu'); equal(a, c)
    json.dumps(c.summary(), allow_nan=False)
    for r in (a, c):
        r.advance_to(.06, r.v*1.001, r.g*.99)
    equal(a, c)
    # A cue checkpoint is explicitly distinct from a legacy native checkpoint.
    with pytest.raises(ValueError, match='ligand budget'):
        unpack_regulation(pack_cue_regulation(a), 'cpu')


@pytest.mark.parametrize('mutation', ['missing', 'correction', 'stock', 'transfer', 'production',
                                     'capacity', 'schema', 'delivery', 'sham_exchange'])
def test_incomplete_or_corrupt_checkpoint_is_rejected_without_repair(mutation):
    r = MovingCueState.attach(native(), SPEC)
    r.advance_to(.01, r.v, r.g)
    data = pack_cue_regulation(r)
    if mutation == 'missing':
        del data['cue_transfers_2']
    elif mutation == 'correction':
        data['cue_transfer_corrections_1'][0] = 1.
    elif mutation == 'stock':
        data['cue_reservoir_2'][0] *= 2.
    elif mutation == 'transfer':
        data['cue_transfers_2'][0] += 1.
    elif mutation == 'production':
        data['reg_budgets_1'][0, 0] += 1.
    else:
        m = json.loads(str(data['cue_metadata']))
        if mutation == 'capacity': m['reservoir_capacity'] *= 2.
        elif mutation == 'schema': m['schema'] = 100
        elif mutation == 'delivery': del m['delivery']['1']['delivery_minimum_ligand']
        elif mutation == 'sham_exchange': m['case'] = 'sham'
        data['cue_metadata'] = np.array(json.dumps(m))
    with pytest.raises(ValueError):
        unpack_cue_regulation(data, 'cpu')


def test_invalid_attachment_geometry_clock_and_nonfinite_state_are_rejected():
    with pytest.raises(ValueError): MovingCueState.attach(native(), dict(SPEC, exchange_rate=-1))
    with pytest.raises(ValueError): MovingCueState.attach(native(time=1.), SPEC)
    with pytest.raises(ValueError): MovingCueState.attach(native(), SPEC, case='unregistered')
    r = MovingCueState.attach(native(), SPEC)
    with pytest.raises(ValueError): r.advance_to(float('nan'), r.v, r.g)
    with pytest.raises(ValueError): r.advance_to(-.01, r.v, r.g)
    r.transfers[1][0] = float('nan')
    with pytest.raises(FloatingPointError): r.audit()
