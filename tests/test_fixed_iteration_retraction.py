import numpy as np
import pytest
from scipy.sparse import eye
from embryo.fixed_iteration_retraction import retract_two_updates


class FakeModel:
    volume_tolerance = 2e-13
    target_volumes = np.array([1.0])
    def _vertices(self, x): return np.asarray(x, dtype=float)
    def quality(self, x): return {'passed': bool(np.isfinite(x).all())}
    def volumes_and_gradients(self, x):
        return np.array([x[0, 0]]), np.array([[[1., 0., 0.]]])
    def metric_matrix(self, x): return eye(1, format='csc')


@pytest.mark.parametrize('value', [1., np.nextafter(1. + 2e-13, 1.),
                                    1. + 2e-13, np.nextafter(1. + 2e-13, np.inf),
                                    1. - 2e-13])
def test_fixed_updates_do_not_branch_on_old_volume_threshold(value):
    result, info = retract_two_updates(FakeModel(), np.array([[value, 0., 0.]]))
    assert info['iterations'] == 2
    assert result[0, 0] == 1.
    assert info['volume_error'] == 0.


def test_nonfinite_mesh_and_singular_constraint_are_rejected():
    with pytest.raises(FloatingPointError):
        retract_two_updates(FakeModel(), np.array([[np.nan, 0., 0.]]))
    class Singular(FakeModel):
        def volumes_and_gradients(self, x): return np.array([x[0,0]]), np.zeros((1,1,3))
    with pytest.raises(np.linalg.LinAlgError):
        retract_two_updates(Singular(), np.array([[1., 0., 0.]]))


def test_bad_geometry_and_insufficient_correction_fail_closed():
    class BadGeometry(FakeModel):
        def quality(self, x): return {'passed': False}
    with pytest.raises(FloatingPointError, match='invalid input mesh'):
        retract_two_updates(BadGeometry(), np.array([[1., 0., 0.]]))
    class WrongGradient(FakeModel):
        def volumes_and_gradients(self, x):
            return np.array([x[0, 0]]), np.array([[[2., 0., 0.]]])
    with pytest.raises(FloatingPointError, match='did not reach volume tolerance'):
        retract_two_updates(WrongGradient(), np.array([[1.01, 0., 0.]]))
