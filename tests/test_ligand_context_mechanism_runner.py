import json
from pathlib import Path

import numpy as np
import pytest

from benchmarks.stage_response import ligand_context_mechanism as runner
from embryo.ligand_context_mechanism import MODES


def cfg():
    parent = json.loads(Path('docs/communication_identity_protocol.json').read_text())
    return dict(parameters=parent['parameters'], ligand_parameters=parent['ligand_parameters'],
                common_signal=parent['common_signal'], **parent['causal'], limits=parent['causal_limits'])


def test_registered_plan_keeps_every_source_without_naive_replicates():
    tasks = runner.plan(cfg())
    assert len(tasks) == len({t['key'] for t in tasks}) == 384
    assert {t['count'] for t in tasks} == {'undivided'}
    assert {t['source_clock'] for t in tasks} == {0, 1}
    for task in tasks:
        assert 0 <= task['pi'] < 24
        assert task['context'] in MODES


def test_paired_effect_uses_preparations_not_family_or_solver_replicates():
    flags = np.zeros((2, 2, 4, 24), bool)
    flags[:, :, MODES.index('local_mean_replay'), :13] = True
    flags[:, :, MODES.index('local_floor_replay'), 0] = True
    out = runner.paired_contrasts(flags, ['BDF', 'Radau'], 24)
    mean, floor = out['robust_paired_contrasts']
    assert mean['resolved'] and mean['direction'] == 1
    assert not floor['resolved'] and floor['direction'] == 1
    assert out['paired_effect_decision_disagreements'] == 0
    assert out['paired_contrasts'][0]['all_preparations'] == 24
    assert out['paired_contrasts'][0]['paired_mean'] == 13/24
    assert out['paired_contrasts'][0]['paired_SE'] > .1
    flags[0, 0, MODES.index('local_mean_replay')] = False
    assert runner.paired_contrasts(flags, ['BDF', 'Radau'], 24)['paired_effect_decision_disagreements'] == 1
    with pytest.raises(ValueError): runner.paired_contrasts(flags[:1], ['BDF', 'Radau'], 24)


def fixture_cases(root, configuration):
    n, P = configuration['cells'], configuration['populations']
    stable = np.array([0, 0, 1, 1]); source = np.broadcast_to(stable, (2, P, n)).copy()
    initial = dict(stable_codes=source, source_codes=np.repeat(source[:, None], 3, axis=1),
                   formation_opposing=np.ones((2, P), bool))
    (root/'cases').mkdir()
    for task in runner.plan(configuration):
        bands = np.array([[.05, 1.7], [.05, 1.7], [2., .05], [2., .05]])
        if task['context'] == 'local_replay': bands[2:] = [.7, .8]
        y = np.zeros(16*n); y[:4*n] = np.c_[bands, np.ones(n), np.full(n, .2)].ravel()
        origin = np.ones((n, 3)); y[7*n:10*n] = 20*origin.ravel()
        z = y.copy(); z[7*n:10*n] = 0
        case = dict(w3_state=y, w3_GNR_origin=origin, phase4_capacities=np.ones(n), phase4_state=np.stack([z, y]))
        for w in range(4): case[f'w{w}_GN'] = bands.copy()
        np.savez_compressed(root/'cases'/(task['key']+'.npz'), **case)
    return initial


def test_all_cell_observations_and_strict_vs_late_flags_are_separate(tmp_path):
    configuration = cfg(); configuration.update(cells=4, populations=2)
    initial = fixture_cases(tmp_path, configuration)
    out = runner.observations(configuration, initial, tmp_path)
    assert len(out['records']) == 32
    assert [r['both_source_and_solver_count'] for r in out['robust_rows']] == [0, 2, 2, 2]
    row = next(r for r in out['rows'] if r['source_clock'] == 0 and r['solver'] == 'Radau' and r['context'] == 'local_mean_replay')
    assert row['G_retained_rescue'] == 4 and row['N_retained_rescue'] == 0
    assert sum(map(sum, row['endpoint_transition_matrix'])) == 8
    assert out['solver_decision_disagreements'] == 0
    assert out['source_decision_disagreements'] == 0
    path = tmp_path/'cases/c0-00-local_mean_replay-undivided-BDF.npz'
    with np.load(path) as data: values = dict(data)
    values['w1_GN'][2:] = [.7, .8]
    np.savez_compressed(path, **values)
    changed = runner.observations(configuration, initial, tmp_path)
    record = changed['records']['c0-00-local_mean_replay-undivided-BDF']
    assert not record['band_retention'][2]
    assert record['late_profile'][2]
    assert changed['solver_decision_disagreements'] > 0
    assert changed['source_decision_disagreements'] > 0


def test_strict_json_rejects_nonfinite_and_atomic_writes(tmp_path):
    with pytest.raises(ValueError): runner.write(tmp_path/'bad.json', dict(x=np.nan))
    runner.write(tmp_path/'good.json', dict(x=np.array([1., 2.])))
    assert json.loads((tmp_path/'good.json').read_text()) == {'x': [1., 2.]}
    assert not (tmp_path/'good.json.tmp').exists()


def test_manufactured_end_to_end_budget_and_solver_qualification(tmp_path):
    from benchmarks.stage_response import communication_identity_audit as audit
    from embryo.ligand_context_mechanism import solve_case
    configuration = cfg()
    configuration.update(cells=3, populations=2, duration=2., division_times=[.5, 1.25],
        rewire_start=.75, rewire_end=1., segments=[0., .5, .75, 1., 1.25, 2.],
        readout_times=[.4, 1., 1.5, 2.], readout_window=.1,
        sample_interval=.05, permutation=[2, 0, 1])
    configuration.pop('source')  # Manufactured fixtures have no scientific parent.
    x = np.array([[.8, 1.2, 2., .2], [.9, 1.1, 2.1, .21], [.7, 1.3, 1.9, .19]])
    initial = dict(x=np.broadcast_to(x, (2, 2, 3, 4)).copy(), F=np.full((2, 2, 3), .062),
                   capacities=np.array([.8, 1., 1.2]), initial_total=np.full(2, 3*.062),
                   production=np.zeros((2, 2)), degradation=np.zeros((2, 2)),
                   stable_codes=np.broadcast_to([0, 1, -1], (2, 2, 3)).copy(),
                   source_codes=np.broadcast_to([0, 1, 2], (2, 3, 2, 3)).copy(),
                   formation_opposing=np.zeros((2, 2), bool))
    (tmp_path/'cases').mkdir()
    book, collected = audit.CheckBook(), {}
    for task in runner.plan(configuration):
        out, _ = solve_case(configuration, initial, task['source_clock'], task['pi'],
                            task['context'], 'undivided', task['solver'])
        np.savez_compressed(tmp_path/'cases'/(task['key']+'.npz'), **out)
        collected[task['key']] = audit.audit_causal_case(configuration, initial, task, out,
                                                        book, configuration['limits'])
    assert book.receipt()['passed'], book.receipt()['failed_checks']
    checks = runner.physical_checks(configuration, initial, tmp_path)
    assert checks['passed'], checks['maxima']
    assert checks['maxima']['gene_budget'] < 1e-11
    assert checks['maxima']['ligand_budget'] < 1e-11
    expected = audit.causal_observations(configuration, initial, collected)
    actual = runner.observations(configuration, initial, tmp_path)
    book = audit.CheckBook(); audit.compare(book, 'reported/causal', runner.clean(actual), audit.clean(expected), atol=1e-12)
    assert book.receipt()['passed'], book.receipt()['failed_checks']
    altered = runner.clean(actual); altered['robust_rows'][0]['both_source_and_solver_count'] += 1
    book = audit.CheckBook(); audit.compare(book, 'reported/causal', altered, audit.clean(expected), atol=1e-12)
    assert any(r['name'] == 'reported/causal/robust_rows/0/both_source_and_solver_count'
               for r in book.receipt()['failed_checks'])
    corrupted = {k: v.copy() for k, v in out.items()}
    corrupted['phase0_internal_state'][1, 4*configuration['cells']] += .01
    book = audit.CheckBook()
    audit.audit_causal_case(configuration, initial, task, corrupted, book, configuration['limits'])
    assert any('accepted/ligand_budget' in r['name'] for r in book.receipt()['failed_checks'])
