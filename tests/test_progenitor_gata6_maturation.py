import numpy as np
import pytest

from benchmarks.stage_response.progenitor_gata6_maturation import TimeMatchedLigand, marker_at_release


def test_identity_clock_replays_the_same_input_from_early_start():
    class Ramp:
        def ligand(self, absolute):
            return .1+.03*absolute
    t=np.array([0.,1.,5.])
    np.testing.assert_allclose(TimeMatchedLigand(Ramp(),31.).ligand(t),.1+.03*(31.+t))
    assert TimeMatchedLigand(Ramp(),2600.).ligand(5.)!=TimeMatchedLigand(Ramp(),31.).ligand(5.)


def test_entry_tolerance_does_not_relabel_pulsed_cell():
    state=np.array([.8*2.202-1e-12,.05*1.856,0.,0.])
    assert marker_at_release('marker',0.,state)=='G'
    assert marker_at_release('marker',1.,state)!='G'
    with pytest.raises(ValueError):
        marker_at_release('marker',0.,state*.5)
