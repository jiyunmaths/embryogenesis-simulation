import numpy as np
from benchmarks.rim_n64_clock import clock_comparisons, force_arrays, rel_pair
from benchmarks.rim_moving_balanced_cap import fixture
from embryo.vertex_mechanics_budgeted import VertexDoublet


def test_force_arrays_are_constrained_and_consistent():
    x, cells, ii = fixture(16, 8)
    model = VertexDoublet(x, cells, ii, gamma_medium=1., gamma_contact=1.2, mobility=.05)
    raw, constrained, velocity, weights = force_arrays(model,x)
    _, grad = model.energy_gradient(x)
    _, volume_grad = model.volumes_and_gradients(x)
    np.testing.assert_allclose(raw,-grad)
    np.testing.assert_allclose(constrained,weights[:,None]*velocity/model.mobility)
    assert np.max(np.abs(np.einsum('kij,ij->k',volume_grad,velocity))) < 1e-12


def _case(dt, n, change):
    return {'gates':{'completed':True}, 'records':[{'accepted_dt':dt}]*n,
            'area_change_fraction':change,'energy_loss_fraction':1e-5}


def test_actual_clock_disjointness_is_required():
    cases={}
    for shape, y in [('control',0.),('shape',1e-4),('volume',1e-7),('combined',1e-4)]:
        for den in (4096,8192):cases[f'{shape}_n64_dt{den}']=_case(1/den,den//128,y)
    result=clock_comparisons(cases)
    assert all(row['disjoint_full_step_passed'] for row in result['branches'].values())
    cases['control_n64_dt4096']['records'][0]['accepted_dt']=1/8192
    assert not clock_comparisons(cases)['branches']['control']['disjoint_full_step_passed']
    assert not rel_pair(1e-7, 1e-7)['passed']
