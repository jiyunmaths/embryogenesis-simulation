"""Short, injected extension controls; no 80-time-unit path is launched."""
import numpy as np
import pytest

from benchmarks import curved_contact_force_extension as extension
from benchmarks import curved_contact_force_pilot as v1
from benchmarks import curved_contact_force_clock_pilot as v2


def parent_snapshot(path):
    model = v1.initialize(2.4)
    np.savez(path, initial_vertices=model.initial_vertices, cell_faces_0=model.cell_faces[0],
             cell_faces_1=model.cell_faces[1], interface_faces=model.interface_faces,
             target_volumes=model.target_volumes)


def test_exact_parent_match_and_mismatch(tmp_path):
    parent = tmp_path/'parent.npz'
    parent_snapshot(parent)
    model = v1.initialize(2.4)
    extension.verify_initial(model, parent)
    model.initial_vertices[0,0] += 1e-10
    with pytest.raises(ValueError, match='initial_vertices'):
        extension.verify_initial(model, parent)


@pytest.mark.parametrize('force_stop', [False, True])
def test_extension_requests_registered_controls_and_saves_complete_or_partial(tmp_path, monkeypatch, force_stop):
    parent = tmp_path/'parent.npz'
    parent_snapshot(parent)
    original = v2.simulate
    seen = []
    def injected(gamma, dt, **kw):
        seen.append((gamma, dt, dict(kw)))
        assert kw['duration'] == 80.
        assert kw['sample_interval'] == .25
        assert kw['maximum_steps'] == 12000
        assert kw['minimum_accepted_dt'] == 1e-8
        return original(gamma, dt, duration=.01, sample_interval=.01, maximum_steps=20,
                        minimum_accepted_dt=.02 if force_stop else 1e-8, journal_path=kw['journal_path'])
    monkeypatch.setattr(v2, 'simulate', injected)
    result = extension.run_case('high_dt010', 2.4, .01, tmp_path, parent)
    assert len(seen) == 1
    assert result['complete'] is not force_stop
    assert result['accepted_steps'] >= 1
    assert result['collision_checked'] is False and result['topology_changed'] is False
    assert result['sha256'] == v1.sha(tmp_path/'high_dt010.npz')
    saved, truncated = v1.read_journal(tmp_path/'high_dt010.journal')
    assert not truncated and saved[-1][1]['event'] == ('stopped' if force_stop else 'finished')
    with np.load(tmp_path/'high_dt010.npz', allow_pickle=False) as z:
        assert np.array_equal(z['final_vertices'], saved[-1][0])


def test_exactly_two_high_tension_paths():
    assert extension.CASES == (('high_dt020', 2.4, .02), ('high_dt010', 2.4, .01))
