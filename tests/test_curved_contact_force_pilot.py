"""Bounded numerical and partial-output controls; no full pilot trajectory."""
import math

import numpy as np
import pytest

from benchmarks.curved_contact_force_pilot import VOLUME, initialize, read_journal, record_arrays, simulate


def test_two_material_conditions_share_exact_initial_mesh():
    control = initialize(1.2)
    high = initialize(2.4)
    assert np.array_equal(control.initial_vertices, high.initial_vertices)
    assert np.array_equal(control.interface_faces, high.interface_faces)
    assert control.gamma_medium == high.gamma_medium == 1
    assert high.gamma_contact > 2*high.gamma_medium
    assert control.volumes_and_gradients(control.initial_vertices)[0] == pytest.approx([VOLUME, VOLUME], rel=2e-13)
    assert control.quality(control.initial_vertices)['passed']


@pytest.mark.parametrize('gamma', [1.2, 2.4])
def test_short_step_descends_energy_and_keeps_volume(gamma):
    model, result = simulate(gamma, .01, duration=.01, sample_interval=.01, maximum_steps=20)
    assert result['complete']
    assert len(result['internal_states']) == len(result['internal_times'])
    diag = result['diagnostics']
    assert np.all(diag['energy_after'] <= diag['energy_before'] + 1e-12)
    assert np.max(diag['maximum_volume_relative_error']) <= 2e-13
    assert result['self_intersection_checked'] is False
    assert result['topology_changes'] == 0


def test_step_limit_preserves_exact_partial_payload_without_pickle():
    model, result = simulate(2.4, .01, duration=.1, sample_interval=.1, maximum_steps=1)
    assert not result['complete']
    assert 'maximum step budget' in result['error']
    assert len(result['internal_states']) == 2
    assert np.array_equal(result['final_vertices'], result['internal_states'][-1])
    assert len(result['attempt_diagnostics']['dt']) >= 1
    arrays = record_arrays(model, result)
    assert np.array_equal(arrays['internal_states'], result['internal_states'])
    assert np.array_equal(arrays['attempt_diagnostics__dt'], result['attempt_diagnostics']['dt'])
    assert all(value.dtype.kind != 'O' for value in arrays.values())


def test_high_and_control_start_with_same_contact_area():
    a = initialize(1.2).geometry(initialize(1.2).initial_vertices)['interface_area']
    b_model = initialize(2.4)
    assert a == pytest.approx(b_model.geometry(b_model.initial_vertices)['interface_area'], abs=1e-14)
    assert a > 0 and math.isfinite(a)


def test_accepted_stall_is_partial_and_journal_is_recoverable(tmp_path):
    journal = tmp_path/'path.journal'
    _, result = simulate(2.4, .01, duration=.1, sample_interval=.1,
                         minimum_accepted_dt=.02, journal_path=journal)
    assert not result['complete'] and 'timestep fell below' in result['error']
    assert len(result['internal_states']) == 2
    recovered, truncated = read_journal(journal)
    assert not truncated
    assert [record[1]['event'] for record in recovered] == ['initial', 'accepted', 'stopped']
    assert np.array_equal(recovered[1][0], result['final_vertices'])
    assert recovered[1][1]['attempts']
    raw = journal.read_bytes()
    journal.write_bytes(raw[:-4])
    recovered, truncated = read_journal(journal)
    assert truncated and [record[1]['event'] for record in recovered] == ['initial', 'accepted']
