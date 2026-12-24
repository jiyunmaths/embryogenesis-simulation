"""Independent event/observable checks and bounded workflow guards."""
import copy
import importlib

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from test_identity_partition_robustness import config, fixture
from embryo import identity_next as native
from embryo import identity_partition_robustness as model
from benchmarks.stage_response import identity_partition_robustness as producer
from benchmarks.stage_response import identity_partition_robustness_audit as reader


def test_bounded_tasks_keep_all_first_six_without_outcome_eligibility_selection():
    cfg = config(); producer.validate(cfg); tasks = producer.tasks(cfg)
    assert len(tasks) == len({row['key'] for row in tasks}) == 288
    assert {row['pi'] for row in tasks} == set(range(6))
    assert {arm: sum(row['arm'] == arm for row in tasks) for arm in cfg['arms']} == {arm: 96 for arm in cfg['arms']}
    with pytest.raises(ValueError, match='first6'):
        producer.validate(dict(cfg, preparations=list(range(1, 7))))


def test_independent_amount_map_matches_physical_random_state_at_original_gate():
    cfg = config(); rng = np.random.default_rng(20261114021); source = fixture()
    y, meta = source['state'].copy(), copy.deepcopy(source['meta']); n = len(meta['capacities'])
    x = y[:4*n].reshape(n, 4); x[:] = rng.uniform(.01, 2., size=x.shape); x[:, 3] *= .3
    for arm in cfg['arms']:
        expected, V, gene = reader.event_map(y, meta['capacities'], arm)
        if arm == 'native_no_birth': actual, m = y.copy(), copy.deepcopy(meta)
        elif arm == 'copy_birth': actual, m = native.divide_concentrations(cfg, y, meta)
        else: actual, m = model.divide_amounts(cfg, y, meta)
        assert_allclose(actual, expected, atol=cfg['limits']['event_conservation'], rtol=0.)
        assert_array_equal(m['capacities'], V)
        upper = reader.envelope(cfg, actual, V)
        assert (upper >= actual[:len(upper)]).all()
        assert np.isfinite(upper).all()


@pytest.mark.parametrize('arm', ['native_no_birth', 'copy_birth', 'biased_birth'])
def test_full_manufactured_path_passes_independent_rates_events_windows_and_envelope(arm):
    cfg = config(); source = fixture(); task = dict(key='manufactured-'+arm, arm=arm,
        origin='sham', context='local', source_clock=0, pi=0, solver='BDF', target_parent=0)
    data, diagnostics = model.solve_case(cfg, source, task, probe=True)
    checks = reader.native.Checks()
    for phase in (0, 1):
        p = f'phase{phase}_'
        reader.native.audit_phase(cfg, data, p, 'local', checks, task['key'])
        reader.strict_budgets(cfg, data, p, checks, task['key'])
        reader.native.probe_jacobian(cfg, data, p, 'local', checks, task['key'])
    reader.audit_event(cfg, data, task, checks)
    reader.native.audit_windows(cfg, data, checks, task['key'])
    reader.metadata_links(data, checks, task['key'])
    assert checks.passed, [row for row in checks.rows if not row['passed']]
    rows = producer.utilities.case_checks(cfg, task, data, diagnostics)+producer.extra_checks(cfg, task, data)
    assert all(row['passed'] for row in rows), [row for row in rows if not row['passed']]
    if arm == 'biased_birth':
        corrupted = copy.deepcopy(data); corrupted['phase1_marker_amount225'][0, 0] += .01
        bad = reader.native.Checks(); reader.metadata_links(corrupted, bad, task['key'])
        assert not bad.passed
        corrupted = copy.deepcopy(data); corrupted['w1_marker_amount225'][0, 0] += .01
        bad = reader.native.Checks(); reader.metadata_links(corrupted, bad, task['key'])
        assert not bad.passed
        corrupted = copy.deepcopy(data)
        corrupted['boundary1_marker_amount225_after'][0, 0] += .01
        bad = reader.native.Checks()
        reader.audit_event(cfg, corrupted, task, bad)
        assert not bad.passed


def synthetic_case(origin, arm):
    dominant = np.array([2., .01]) if origin == 'sham' else np.array([.01, 1.8])
    result = {}
    for wi in range(3):
        n = 1 if arm == 'native_no_birth' or wi == 0 else 2
        V = np.ones(1) if n == 1 else np.array([.45, .55])
        x = np.tile(np.r_[dominant, 2., .2], (n, 1))
        if arm == 'biased_birth' and wi:
            x[:, 2] += .3  # GN strict bands persist while profile fidelity fails.
        stock = V[:, None]*np.tile(np.r_[dominant, 2.], (n, 1))
        state = np.zeros(16*n); state[:4*n] = x.ravel()
        state[7*n:10*n] = (stock*(20. if wi == 0 else 50. if wi == 1 else 100.)).ravel()
        p = f'w{wi}_'
        result.update({p+'capacities': V, p+'target': np.ones(n, bool), p+'GN': np.tile(dominant, (n, 1)),
            p+'GNRE': x, p+'state': state, p+'parent_index': np.zeros(n, int),
            p+'marker_amount200': stock.copy(), p+'production_origin200': np.zeros((n, 3)),
            p+'marker_amount225': stock.copy(), p+'production_origin225': stock*20.})
    return result


def test_independent_summary_separates_strict_regeneration_from_profile_fidelity_and_rejects_count_tamper():
    cfg = config(); index, cases = [], {}
    for clock in (0, 1):
      for solver in ('BDF', 'Radau'):
       for origin in ('sham', 'pulse'):
        for arm in cfg['arms']:
            row = dict(context='local', source_clock=clock, pi=0, origin=origin, arm=arm, solver=solver)
            row['key'] = producer.case_key(row); index.append(row); cases[row['key']] = synthetic_case(origin, arm)
    load = lambda row: cases[row['key']]
    report = producer.summarize(cfg, index, load); reconstructed = reader.reconstruct(cfg, index, load)
    checks = reader.native.Checks(); reader.native.compare_report(report, reconstructed, checks)
    assert checks.passed
    assert report['selected_outcome_disagreements'] == []
    for row in report['grouped']:
        assert row['strict_band_retention_count'] == row['regenerated_retention_count'] == 1
        assert row['no_birth_profile_fidelity_count'] == (0 if row['arm'] == 'biased_birth' else 1)
    altered = copy.deepcopy(report); altered['grouped'][0]['regenerated_retention_count'] = 0
    bad = reader.native.Checks(); reader.native.compare_report(altered, reconstructed, bad)
    failed = [row for row in bad.rows if not row['passed']]
    assert len(failed) == 1 and failed[0]['name'] == 'reported/grouped/0/regenerated_retention_count'


def test_reader_has_no_import_of_new_producer_or_kernel():
    text = __import__('inspect').getsource(importlib.import_module(reader.__name__))
    assert 'from embryo' not in text
    assert 'import identity_partition_robustness as' not in text
