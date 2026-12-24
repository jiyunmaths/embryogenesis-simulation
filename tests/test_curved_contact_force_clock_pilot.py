"""Clock-carry and partial-recovery controls, not the full pilot."""
from fractions import Fraction

import numpy as np

from benchmarks.curved_contact_force_clock_pilot import record_arrays, simulate
from benchmarks import curved_contact_force_clock_pilot as pilot
from benchmarks.curved_contact_force_pilot import read_journal


def test_dt_001_passes_old_225_stop_and_preserves_exact_clock(tmp_path):
    journal = tmp_path/'clock.journal'
    model, result = simulate(1.2, .01, duration=3., sample_interval=.25, journal_path=journal)
    assert result['complete'], result.get('error')
    assert result['final_time'] == 3.
    assert len(result['clock_diagnostics']) == len(result['diagnostics']['accepted_dt'])
    assert np.min(result['diagnostics']['accepted_dt']) > 1e-8
    total = sum((Fraction.from_float(float(h)) for h in result['diagnostics']['accepted_dt']), Fraction())
    clock = result['clock_state']
    assert total == Fraction(int(clock['physical_time_numerator']), int(clock['physical_time_denominator']))
    saved, truncated = read_journal(journal)
    assert not truncated
    accepted = [record for record in saved if record[1]['event'] == 'accepted']
    assert len(accepted) == len(result['clock_diagnostics'])
    assert accepted[-1][1]['clock_state'] == clock
    assert accepted[-1][1]['clock_step'] == result['clock_diagnostics'][-1]
    assert np.array_equal(accepted[-1][0], result['final_vertices'])
    arrays = record_arrays(model, result)
    assert all(v.dtype.kind != 'O' for v in arrays.values())
    assert len(arrays['clock_diagnostics__physical_time_numerator']) == len(accepted)


def test_small_step_stops_after_recorded_commit_and_recovers(tmp_path):
    journal = tmp_path/'short.journal'
    _, result = simulate(2.4, .01, duration=.1, sample_interval=.1,
                         minimum_accepted_dt=.02, journal_path=journal)
    assert not result['complete'] and 'timestep fell below' in result['error']
    records, truncated = read_journal(journal)
    assert not truncated
    assert [v[1]['event'] for v in records] == ['initial', 'accepted', 'stopped']
    assert np.array_equal(records[1][0], result['final_vertices'])
    assert records[1][1]['clock_state'] == result['clock_state']
    assert records[1][1]['attempts']
    raw = journal.read_bytes()
    journal.write_bytes(raw[:-3])
    records, truncated = read_journal(journal)
    assert truncated and [v[1]['event'] for v in records] == ['initial', 'accepted']


def test_clock_rejection_keeps_previous_mesh_and_retains_trial(tmp_path, monkeypatch):
    class InvalidTrial:
        initial_vertices = np.array([[0., 0., 0.], [1., 0., 0.]])

        def step(self, vertices, requested):
            attempt = dict(dt=2 * requested, accepted=True, reason='solver accepted')
            return vertices + 7., dict(accepted_dt=2 * requested, attempts=[attempt])

    monkeypatch.setattr(pilot.V1, 'initialize', lambda gamma_contact: InvalidTrial())
    journal = tmp_path/'rejected-clock.journal'
    _, result = simulate(1.2, .01, duration=.25, sample_interval=.25, journal_path=journal)

    assert not result['complete']
    assert 'exceeds the requested interval' in result['error']
    assert result['final_time'] == 0.
    assert result['clock_state']['accepted_steps'] == 0
    assert np.array_equal(result['final_vertices'], InvalidTrial.initial_vertices)
    records, truncated = read_journal(journal)
    assert not truncated
    assert [item[1]['event'] for item in records] == ['initial', 'stopped']
    assert np.array_equal(records[-1][0], InvalidTrial.initial_vertices)
    assert records[-1][1]['attempts'][0]['reason'] == 'solver accepted'
