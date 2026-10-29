import pytest
from embryo.fresh_moving_neighbors_refinement import retimed_clock

def test_refinement_preserves_physical_clock_and_intervals():
    c=retimed_clock(258.,.001875,.0009375,140800,80)
    assert c['step_number']*c['dt']==258.
    assert c['steps']*c['dt']==264.
    assert c['save_every']*c['dt']==.15
    assert (c['steps']-c['step_number'])*c['dt']==6.

@pytest.mark.parametrize('time,dt,steps',[(264.,.001875,140800),(258.,.00375,70400),(258.,.001875,140801)])
def test_reject_unregistered_source(time,dt,steps):
    with pytest.raises(ValueError):retimed_clock(time,dt,.0009375,steps,80)
