import numpy as np
import pytest
from embryo.deformable_gap_midpoint import bonded_midpoint_step


class Retraction:
    def retract_volumes(self, x):
        return x.copy(), {'correction_norm': 0.}


class LinearBonded:
    def __init__(self):
        self.model = Retraction()
        self.b = np.array([[1., 0., 0.]])

    def solve(self, x, gap, force, bonded):
        assert gap == 0. and bonded
        v = -x.copy()
        return {'velocity': np.r_[v.ravel(), 0.], 'dissipation': float(np.sum(v*v))}


def test_midpoint_step_uses_midpoint_velocity_and_signed_work():
    model = LinearBonded(); x = np.array([[1., 2., 3.]])
    end, mid, start, info, hr, fr, work, diss = bonded_midpoint_step(model, x, .25, .1, lambda t: 2*t)
    np.testing.assert_allclose(mid, .95*x)
    np.testing.assert_allclose(end, .905*x)
    assert work == pytest.approx(.6*(end[0,0]-x[0,0]))
    assert diss == pytest.approx(.1*np.sum(mid*mid))
    assert hr['correction_norm'] == fr['correction_norm'] == 0.


def test_fixed_bond_linear_global_error_decreases_quadratically():
    model = LinearBonded(); errors=[]
    for steps in (10,20,40):
        x=np.array([[1., 0., 0.]])
        for k in range(steps):
            x,*_=bonded_midpoint_step(model,x,k/steps,1/steps,lambda t: 0.)
        errors.append(abs(x[0,0]-np.exp(-1.)))
    assert errors[0]/errors[1]>3.5
    assert errors[1]/errors[2]>3.5
