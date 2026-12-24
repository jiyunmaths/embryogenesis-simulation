"""Saved-output audit checks without executing GPU mechanics or new science."""
import importlib.util
import json
from pathlib import Path
import numpy as np
import pytest

FILE = Path(__file__).parents[1]/'archive/study-runs/2026-11-06-moving-identity-cue/final_review.py'
SPEC = importlib.util.spec_from_file_location('moving_cue_final_review_test', FILE)
M = importlib.util.module_from_spec(SPEC); SPEC.loader.exec_module(M)


def test_three_conservation_laws_are_independently_reconstructed():
    initial = dict(Q=8., R=20., PBU=np.zeros(3), T=0.)
    states = np.array([[1., 1., 1., 1., 4., 4., 0., 0., 0., 20., 0.],
                       [1., 1., 1., 1., 6., 7., 2., 0., 0., 17., 3.]])
    assert M._budget_error(states, 2, initial) == 0.
    states[-1, -2] += .5
    assert M._budget_error(states, 2, initial) == pytest.approx(.5/20)


def test_solver_pair_checks_chemical_and_reservoir_amounts(tmp_path):
    files = []
    for name in ('Radau', 'BDF'):
        path = tmp_path/(name+'.npz')
        state = np.ones((3, 11)); state[:, -2] = 20.
        if name == 'BDF':
            state[1, 2] *= np.exp(.002); state[2, -2] *= np.exp(.003)
        np.savez(path, times=np.array([24., 27., 30.]), ids=[1, 2], amount_states=state)
        files.append(dict(variant=name, files=[dict(path=str(path))]))
    result = M._solver_pair(*files)
    assert result['amount_log'] == pytest.approx(.002)
    assert result['reservoir_log'] == pytest.approx(.003)
    assert result['native_knots'] == 3
    changed = tmp_path/'changed.npz'
    np.savez(changed, times=[24., 27.1, 30.], ids=[1, 2], amount_states=np.ones((3, 11)))
    files[1]['files'][0]['path'] = str(changed)
    with pytest.raises(AssertionError):
        M._solver_pair(*files)


@pytest.mark.parametrize('minimum,samples,delivered', [(6., 3, True), (5., 3, False), (None, 0, False)])
def test_missing_delivery_is_a_scientific_outcome_not_a_false_pass(minimum, samples, delivered):
    history = [dict(cue=dict(paths={str(p):dict(delivery=dict(delivery_minimum_ligand=minimum,
        delivery_stage_samples=samples)) for p in (1, 2)}))]
    references = [dict(metadata=dict(local_ligand_bounds=dict(
        delivery=dict(minimum=minimum, checked=samples), recovery=dict(minimum=.3, maximum=6., checked=3))))]
    result = M._delivery(history, references, dict(chemistry=dict(alpha=10., K=.9), fold_margin=.1))
    assert result['delivered'] is delivered


def reference_fixture(tmp_path):
    source = tmp_path/'source'; folder = tmp_path/'reference'; source.mkdir(); folder.mkdir()
    times = np.array([24., 27., 30.]); ids = [31, 32]; v = np.array([1., 1.4])
    y = np.array([[2., 8.], [.7, .1], [3., 6.]])
    scale = np.stack((v, v, .1*v)); a = y*scale
    states = np.tile(np.r_[a.ravel(), 0., 0., 0., 240., 0.], (3, 1))
    epoch = folder/'epoch-000.npz'; np.savez(epoch, times=times, ids=ids, amount_states=states)
    geometry = source/'native-geometry.npz'; np.savez(geometry, times_0=times, ids_0=ids, volumes_0=np.tile(v, (3, 1)))
    initial = dict(initial_amounts=a.tolist(), initial_budgets=[0., 0., 0.])
    (source/'initial-reference.json').write_text(json.dumps(initial))
    history = [dict(time=float(t), ids=ids, volumes=v.tolist(), paths={'2':dict(
        concentrations=[y.tolist()], amounts=[a.tolist()])}) for t in times]
    result = dict(complete=True, passed=True, checks=dict(valid=True), variant='Radau_original',
        source_sha256={}, files=[dict(path=str(epoch), sha256=M._sha(epoch))],
        errors=dict(online=0.), metadata=dict(initial_reservoir_amount=240., budget_error=0.,
            budget_witness=dict(state=states[0].tolist()), internal_states_checked=3, minimum_amount=.1),
        samples=[dict(observation=i, time=float(t), ids=ids, concentrations=y.tolist()) for i,t in enumerate(times)])
    (folder/'result.json').write_text(json.dumps(result))
    config = dict(chemistry=dict(eta=.1), limits=dict(budget=1e-8, online_reference_log=.001))
    return folder, source, history, config


def test_reference_audit_uses_epoch_arrays_and_reconstructs_online_values(tmp_path):
    folder, source, history, config = reference_fixture(tmp_path)
    audit, rebuilt = M._reference(folder, source, history, [], config, {})
    assert audit['native_budget'] == 0. and audit['online_log'] < 1e-15
    assert audit['samples_checked'] == 3
    np.testing.assert_array_equal(rebuilt[1]['paths']['2']['amounts'], history[1]['paths']['2']['amounts'])


@pytest.mark.parametrize('damage', ['hash', 'budget_witness', 'native_budget', 'online'])
def test_corrupt_reference_evidence_cannot_be_promoted(tmp_path, damage):
    folder, source, history, config = reference_fixture(tmp_path)
    path = folder/'result.json'; result = json.loads(path.read_text())
    if damage == 'hash':
        result['files'][0]['sha256'] = '0'*64
    elif damage == 'budget_witness':
        result['metadata']['budget_witness']['state'][-2] += 1.
    elif damage == 'native_budget':
        epoch = folder/'epoch-000.npz'
        with np.load(epoch) as data:
            arrays = {k:data[k] for k in data.files}
        arrays['amount_states'][1, -2] += 1.
        np.savez(epoch, **arrays); result['files'][0]['sha256'] = M._sha(epoch)
    else:
        history[1]['paths']['2']['concentrations'][0][0][0] *= 1.01
    path.write_text(json.dumps(result))
    with pytest.raises(ValueError):
        M._reference(folder, source, history, [], config, {})
