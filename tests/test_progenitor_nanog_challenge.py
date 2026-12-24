import numpy as np

from benchmarks.stage_response import progenitor_nanog_challenge as pulse


def test_subunit_pulses_are_sampled_at_both_boundaries_on_absolute_clock():
    onset=16.39106372929642
    release=onset+.01
    clock=pulse.time_grid(onset,release,2600)
    assert clock[0]==onset and release in clock and clock[-1]==2600
    assert sum(clock<release)>=2 and np.all(np.diff(clock)>0)
    def blocked(t):
        return np.tile(t-onset,(4,1))
    def washed(t):
        return np.tile((release-onset)+2*(t-release),(4,1))
    x=pulse.switched_state(blocked,washed,clock,release)
    np.testing.assert_equal(x[clock==release,0],release-onset)
    np.testing.assert_equal(x[-1,0],(release-onset)+2*(2600-release))


def test_erk_block_leaves_current_markers_and_erk_deactivation_intact():
    cell=pulse.parent.model.make_cell(.94)
    blocked=pulse.parent.model.make_cell(0.)
    x=np.array([.9,.8,.4,.3])
    np.testing.assert_allclose(blocked.rhs(x,.02)[:3],cell.rhs(x,.02)[:3])
    np.testing.assert_allclose(blocked.rhs(x,.02)[3],cell.rhs(x,0.)[3])
    assert blocked.rhs(x,.02)[3]<0<cell.rhs(x,1.)[3]
