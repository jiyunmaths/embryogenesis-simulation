import numpy as np
import pytest
from scipy.sparse import diags
from scipy.sparse.linalg import splu
from benchmarks.rim_force_metric_diagnostic import constrained
from benchmarks.rim_line_friction_restricted_motion import model_and_start

@pytest.mark.parametrize('shape',['control','shape'])
def test_projected_kkt_matches_independent_static_assembly(shape):
    model,x,*_=model_and_start(shape)
    vel,info=model.velocity(x)
    _,g=model.energy_gradient(x); _,vg=model.volumes_and_gradients(x)
    B=(model.P.T@diags(model.metric_weights(x))@model.P).tocsc()
    expected=constrained(model.P.T@g,np.array([model.P.T@v for v in vg]),splu(B).solve)
    assert np.allclose(vel,model.P@expected['velocity'],rtol=1e-11,atol=1e-12)
    assert np.allclose(info['multipliers'],expected['pressure'],rtol=1e-11,atol=1e-12)
    assert info['kkt_residual']<1e-10
    assert info['maximum_volume_rate']<1e-10
    assert abs(info['energy_rate']+info['dissipation_rate'])<1e-10

@pytest.mark.parametrize('shape',['control','shape'])
def test_step_and_newton_stay_on_subspace_and_preserve_volume(shape):
    model,x,*_=model_and_start(shape)
    q=model.coarse(x);q[0,0]+=0.001
    displaced=model.P@q
    corrected,correction=model.retract_volumes(displaced)
    assert correction['newton_iterations']>0
    assert np.max(abs(corrected-model.P@model.coarse(corrected)))<1e-13
    volumes,_=model.volumes_and_gradients(corrected)
    assert np.max(abs(volumes-model.target_volumes)/model.target_volumes)<1e-10
    y,step=model.step(x,1/4096)
    assert np.max(abs(y-model.P@model.coarse(y)))<1e-13
    assert step['maximum_volume_relative_error']<1e-10
    assert step['energy_after']<=step['energy_before']+1e-11
    assert step['energy_accounting_defect']<=step['energy_accounting_tolerance']


def test_off_subspace_perturbation_is_rejected():
    model,x,*_=model_and_start('control')
    x[model.ncoarse,0]+=1e-5
    with pytest.raises(ValueError,match='subspace'):model.velocity(x)
