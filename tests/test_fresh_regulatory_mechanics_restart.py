"""Bounded dispatch, matched inputs, independent audit and live feedback wiring."""
from copy import deepcopy
import importlib.util
import os
from pathlib import Path
import sys

import numpy as np
import pytest

HERE = Path(__file__).resolve().parents[1]/'archive/study-runs/2026-10-30-fresh-regulatory-mechanics-restart'
spec = importlib.util.spec_from_file_location('mechanics_controls_test', HERE/'run.py')
C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)


def test_bounded_inventory_preserves_every_mechanical_parameter():
    original = C.R.read(C.BASE/'protocol.json'); untouched = deepcopy(original)
    jobs = C.jobs(original); refs = C.reference_jobs(jobs)
    assert len(jobs) == 6 and len(refs) == 24 and original == untouched
    assert {j['branch'] for j in jobs} == {'material', 'polarity', 'combined'}
    for job in jobs:
        old = next(j for j in original['jobs'] if j['clock'] == job['clock'])
        assert job['mechanical_config'] == old['mechanical_config']
        assert job['history'] == 1201
    assert {(j['method'], j['rtol'], j['atol'], j['max_step']) for j in refs} == {
        (method, rtol, rtol/100, .0046875) for method in ('Radau', 'BDF') for rtol in (1e-12, 1e-13)}
    assert len({j['key'] for j in refs}) == 24


def test_matched_signature_excludes_only_the_intervention():
    a = C.R.read(C.BASE/'h1201_control_fine/initial-signature.json')
    b = deepcopy(a); b['feedback_spec'].update(cg=.25, ca=.35, chi=.35)
    assert C.initial_state(a) == C.initial_state(b) and a != b
    b['feedback_spec']['n_star'] *= 1.01
    assert C.initial_state(a) != C.initial_state(b)
    b = deepcopy(a); b['arrays']['polarity']['sha256'] = 'changed'
    assert C.initial_state(a) != C.initial_state(b)


def test_live_lineage_keys_equal_json_keys_without_relaxing_state_checks():
    import json
    live = C.R.read(C.BASE/'h1201_control_fine/initial-signature.json')
    live['addresses'] = {int(k): v for k, v in live['addresses'].items()}
    saved = json.loads(json.dumps(live))
    assert live != saved and C.initial_state(live) == C.initial_state(saved)
    saved['addresses']['0'] = 'different-lineage'
    assert C.initial_state(live) != C.initial_state(saved)


def load_audit():
    spec = importlib.util.spec_from_file_location('mechanics_audit_test', HERE/'review.py')
    module = importlib.util.module_from_spec(spec)
    old = sys.modules.get('run'); sys.modules['run'] = C
    try: spec.loader.exec_module(module)
    finally:
        if old is None: sys.modules.pop('run')
        else: sys.modules['run'] = old
    return module


def test_independent_audit_reconstructs_the_accepted_baseline():
    audit = load_audit(); p = C.R.read(C.BASE/'protocol.json'); config = p['config']
    histories = []
    for clock in ('fine', 'refined'):
        folder = C.BASE/f'h1201_control_{clock}'
        h, result = audit.audit_path(folder, config['chemistry'], config['limits'], lambda *args: None)
        assert result['formation'] == C.R.read(folder/'result.json')['formation']
        histories.append(h)
    actual = audit.clock_pair(*histories, config['limits'])
    expected = C.R.read(C.BASE/'pairs/control.json')
    for key in ('passed', 'cell_specific_claims_qualified', 'cellwise_profile_agreement'):
        assert actual[key] == expected[key]
    for key, value in actual['errors'].items(): assert abs(value-expected['errors'][key]) < 1e-12
    bad = deepcopy(histories[1]); bad[-1]['axis_ratio'] *= 1.1
    assert not audit.clock_pair(histories[0], bad, config['limits'])['passed']


def test_native_reference_audit_detects_budget_corruption(tmp_path):
    audit = load_audit()
    t = np.array([0., .1]); ids = np.array([0]); v = np.ones((2, 1))
    states = np.array([[1., 2., .3, 0., 0., 0.], [1., 2., .4, .1, 0., 0.]])
    geometry = tmp_path/'geometry.npz'; native = tmp_path/'native.npz'
    np.savez(geometry, times_0=t, ids_0=ids, volumes_0=v)
    def save(): np.savez(native, times_0=t, ids_0=ids, amount_states_0=states)
    save()
    samples = [dict(time=float(t[i]), ids=[0], concentrations=(states[i, :3]/[1., 1., .1]).reshape(3, 1).tolist(),
                    budget=states[i, -3:].tolist()) for i in range(2)]
    assert audit.audit_native(native, geometry, [], samples, .3, {'eta': .1}, {'continuous_budget': 1e-8}) < 1e-15
    states[-1, -3] += .02; samples[-1]['budget'][0] += .02; save()
    with pytest.raises(AssertionError):
        audit.audit_native(native, geometry, [], samples, .3, {'eta': .1}, {'continuous_budget': 1e-8})


@pytest.mark.parametrize('method', ['Radau', 'BDF'])
def test_native_audit_reconstructs_all_31_baseline_births(method):
    audit = load_audit(); c = C.R.read(C.BASE/'protocol.json')['config']
    source = C.BASE/'h1201_control_fine'
    reference = C.R.DEST/f'fine_{method}_stricter_quarter_step'
    initial = np.array(C.R.read(source/'history.json')[0]['paths']['2']['amounts'])[0, 2].sum()
    error = audit.audit_native(reference/'native.npz', source/'native-geometry.npz',
        C.R.read(source/'events.json'), C.R.read(reference/'samples.json'), initial, c['chemistry'], c['limits'])
    assert error <= C.R.read(reference/'result.json')['errors']['budget']+1e-18


@pytest.mark.skipif(os.environ.get('EMBRYO_CUDA_TESTS') != '1', reason='Explicit CUDA opt-in')
def test_actual_grid120_start_matches_saved_baseline():
    import torch
    from embryo.fresh_regulatory_gpu import FreshRegulatoryGpu
    from embryo.fresh_regulatory_assays import initial_signature
    from embryo.model import Config
    torch.set_num_threads(1)
    p = C.R.read(C.BASE/'protocol.json'); job = C.jobs(p)[0]
    sim = FreshRegulatoryGpu.fresh(Config(**job['mechanical_config']), p['config']['chemistry'],
                                  p['config']['branches'][job['branch']])
    saved = C.R.read(C.BASE/'h1201_control_fine/initial-signature.json')
    assert C.initial_state(initial_signature(sim)) == C.initial_state(saved)


@pytest.mark.skipif(os.environ.get('EMBRYO_CUDA_TESTS') != '1', reason='Explicit CUDA opt-in')
def test_four_branches_share_inputs_and_use_continuous_feedback():
    import gc
    import torch
    from embryo.fresh_regulatory_gpu import FreshRegulatoryGpu
    from embryo.fresh_regulatory_assays import initial_signature
    from embryo.model import Config
    c = C.R.read(C.BASE/'protocol.json')['config']
    initial = None
    for branch in ('control', *C.BRANCHES):
        config = Config(seed=1201, grid=32, extent=1.6, dt=.000234375, max_cells=32,
                        feedback=False, differentiation=False, signal_partition_noise=0.)
        sim = FreshRegulatoryGpu.fresh(config, c['chemistry'], c['branches'][branch])
        signature = C.initial_state(initial_signature(sim))
        if initial is None: initial = signature
        else: assert signature == initial
        sim.time = .3
        sim.regulatory.amounts[2][:, 0] *= 1.5
        tension, adhesion, chi, response = sim.coefficients()
        assert chi == c['branches'][branch]['chi']
        assert float(response[0]) > 0
        assert float(tension[0]) > config.surface_tension if branch in ('material', 'combined') else float(tension[0]) == config.surface_tension
        del sim; gc.collect(); torch.cuda.empty_cache()
