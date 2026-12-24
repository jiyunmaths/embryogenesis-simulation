"""Causal contrast, kinship accounting, exact intervention and fail-closed launch."""
from copy import deepcopy
import importlib.util
from pathlib import Path
from types import SimpleNamespace
import sys
import subprocess
import numpy as np
import pytest
from embryo.division_feedback_assays import (withdraw_feedback, original_feedback_signature,
    family_measurement, interaction)

REPO = Path(__file__).resolve().parents[1]
HERE = REPO/'archive/study-runs/2026-11-05-division-feedback'
spec = importlib.util.spec_from_file_location('division_feedback_run', HERE/'run.py')
C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)


def test_withdrawal_changes_only_material_coefficients_and_rejects_repeat():
    s = dict(cg=.25, ca=.35, chi=0., origin=0., ramp_duration=.3, n_star=4.2)
    sim = SimpleNamespace(time=16.2, host=SimpleNamespace(divisions={}), feedback_spec=s,
                          phase=np.array([.1, .2]), amounts=np.array([1., 2.]))
    old = deepcopy(sim.__dict__); event = withdraw_feedback(sim)
    assert sim.feedback_spec == dict(s, cg=0., ca=0.) and s == old['feedback_spec']
    np.testing.assert_array_equal(sim.phase, old['phase']); np.testing.assert_array_equal(sim.amounts, old['amounts'])
    assert event['before'] == s and event['after'] == sim.feedback_spec
    with pytest.raises(ValueError): withdraw_feedback(sim)
    for time, divisions in [(16.1, {}), (16.2, {31: 'active'})]:
        sim.time = time; sim.host.divisions = divisions; sim.feedback_spec = s
        with pytest.raises(ValueError): withdraw_feedback(sim)


def test_entry_comparison_does_not_hide_state_or_polarity_changes():
    base = dict(feedback_spec=dict(cg=.25, ca=.35, chi=0., n_star=4.2), arrays={'carry': 'exact'})
    off = deepcopy(base); off['feedback_spec'].update(cg=0., ca=0.)
    assert original_feedback_signature(off) == base
    changed = deepcopy(off); changed['arrays']['carry'] = 'different'
    assert original_feedback_signature(changed) != base
    for changes in (dict(chi=.35), dict(cg=.1), dict(ca=.35)):
        changed = deepcopy(off); changed['feedback_spec'].update(changes)
        with pytest.raises(ValueError): original_feedback_signature(changed)


def example():
    addresses = [format(i, '05b') for i in range(32)]
    parents = [i//2 for i in range(32)]
    graph = np.zeros((32, 32))
    for i in range(32): graph[i, (i+1)%32] = graph[(i+1)%32, i] = 1.
    n = np.exp(np.sin(np.arange(32)*.7))
    row = dict(addresses=addresses, parents=parents, volumes=np.ones(32).tolist(),
        conductance=graph.tolist(), paths={'2': {'concentrations': [[n.tolist(), n.tolist(), n.tolist()]]}})
    return row, graph, n


def test_family_collapse_removes_duplication_and_preserves_original_sister_mask():
    entry, graph, n = example()
    baseline = family_measurement(entry, entry)
    wave = deepcopy(entry)
    wave.update(addresses=[a+b for a in entry['addresses'] for b in '01'],
        parents=list(np.repeat(np.arange(32), 2)), volumes=[.25, .75]*32)
    wave['conductance'] = np.kron(graph, np.ones((2, 2))/4).tolist()
    wave['paths']['2']['concentrations'] = [[np.repeat(n, 2).tolist()]*3]
    result = family_measurement(wave, entry)
    np.testing.assert_allclose(result['N'], n, rtol=1e-15)
    np.testing.assert_allclose(result['volume'], 1.)
    np.testing.assert_allclose(result['graph'], graph)
    assert result['sister_exclusion_mask'] == baseline['sister_exclusion_mask']
    assert result['sister_exclusion_mask'][0][1] is False
    assert result['sister_exclusion_mask'][0][2] is True
    assert result['moran_excluding_original_sisters'] == pytest.approx(baseline['moran_excluding_original_sisters'])
    wave['addresses'][0] = wave['addresses'][1]
    with pytest.raises(ValueError): family_measurement(wave, entry)


def test_family_concentration_is_volume_weighted_before_log():
    entry, graph, n = example(); wave = deepcopy(entry)
    wave.update(addresses=[a+b for a in entry['addresses'] for b in '01'], volumes=[.25, .75]*32)
    wave['conductance'] = np.kron(graph, np.ones((2, 2))/4).tolist()
    uneven = np.repeat(n, 2)*np.tile([.4, 1.2], 32)
    wave['paths']['2']['concentrations'] = [[uneven.tolist()]*3]
    np.testing.assert_allclose(family_measurement(wave, entry)['N'], n)


def test_factorial_contrast_subtracts_shared_division_and_withdrawal_effects():
    values = dict(on_division=.3, on_no_division=.1, off_division=.5, off_no_division=.3)
    assert interaction(values) == pytest.approx(0.)
    values['on_division'] += .08
    assert interaction(values) == pytest.approx(.08)
    values['off_division'] = None
    assert interaction(values) is None


def test_matched_inventory_reuses_no_new_physics_and_all_reference_methods():
    jobs, refs = C.inventory()
    old = C.R.read(C.ON_ROOT/'protocol.json')
    assert jobs == old['jobs'] and refs == old['references']
    assert len(jobs) == 4 and len(refs) == 16
    assert C.BASE == C.ROOT/'no_division' and C.BASE != C.ON_BASE
    assert C.DUE == old['config']['due']
    for name in ('audit.py', 'reference.py', 'worker.py'):
        assert (HERE/name).read_bytes() == (HERE.with_name('2026-11-05-whole-generation-1202')/name).read_bytes()


def test_failed_source_check_prevents_all_scientific_execution(monkeypatch, tmp_path):
    monkeypatch.setitem(sys.modules, 'run', C)
    spec = importlib.util.spec_from_file_location('division_feedback_coordinator', HERE/'study.py')
    S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
    monkeypatch.setattr(S, 'ROOT', tmp_path)
    monkeypatch.setattr(S.R, 'read', lambda path: {'jobs': [], 'references': []} if Path(path).name == 'protocol.json' else {'state': 'prepared'})
    monkeypatch.setattr(S.R, 'verify', lambda value: None)
    states = []; calls = []
    monkeypatch.setattr(S, 'write', lambda path, value: states.append(value))
    def fail(command, **kwargs):
        calls.append(command)
        assert command[-1] == 'validate-source'
        raise subprocess.CalledProcessError(1, command)
    monkeypatch.setattr(S.subprocess, 'run', fail)
    with pytest.raises(subprocess.CalledProcessError): S.run()
    assert len(calls) == 1 and states[-1]['state'] == 'failed' and states[-1]['completed_new_paths'] == 0
