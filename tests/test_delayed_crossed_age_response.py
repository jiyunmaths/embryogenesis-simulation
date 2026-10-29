import numpy as np
import pytest
from embryo import delayed_crossed_age_response as delayed


def test_wait_endpoint_preserves_full_tissue_and_is_a_copy():
    u=np.ones((161,2,16));u[-1]=np.arange(32).reshape(2,16)+1
    end=delayed.endpoint(u,delayed.WAIT_TIMES)
    np.testing.assert_array_equal(end,u[-1])
    end[0,3]=999
    assert u[-1,0,3]==4


@pytest.mark.parametrize('path',[np.ones((160,2,16)),np.zeros((161,2,16)),np.full((161,2,16),np.nan)])
def test_invalid_wait_rejected(path):
    with pytest.raises(ValueError):delayed.endpoint(path,delayed.WAIT_TIMES)


def test_wrong_wait_clock_rejected():
    with pytest.raises(AssertionError):delayed.endpoint(np.ones((161,2,16)),delayed.WAIT_TIMES+1)


def test_each_solver_keeps_its_own_neighbors_and_signed_amounts():
    ends={'dop':np.ones((2,16)),'radau':np.full((2,16),1.01)}
    volumes=np.arange(16)+1.
    trials,fractions=delayed.safe_initials(ends,volumes,2,.01)
    for method,u in ends.items():
        np.testing.assert_array_equal(trials[method]['control']['initial'],u)
        for label,sign in [('minus',-1),('plus',1)]:
            after=np.array(trials[method][label]['initial'])
            expected=np.zeros_like(u);expected[0,2]=sign*.01
            np.testing.assert_allclose((after-u)*volumes,expected,atol=1e-14)
            np.testing.assert_array_equal(np.delete(after,2,axis=1),np.delete(u,2,axis=1))
            np.testing.assert_array_equal(after[1],u[1])
    assert trials['dop']['control']!=trials['radau']['control']
    assert fractions['dop']>fractions['radau']


def test_unsafe_dose_in_either_endpoint_stops_without_resizing():
    ends={'dop':np.ones((2,16)),'radau':np.ones((2,16))}
    ends['radau'][0,2]=.01
    with pytest.raises(ValueError,match='10%'):delayed.safe_initials(ends,np.ones(16),2,.01)


def test_common_dose_uses_all_contexts_and_solver_endpoints_with_margin():
    a=dict(dose=.01,cell=0,volumes=[2.,1.],challenge_initial={'dop':[[1.,1.],[1.,1.]],'radau':[[1.,1.],[1.,1.]]})
    b=dict(a,challenge_initial={'dop':[[.02,1.],[1.,1.]],'radau':[[.01,1.],[1.,1.]]})
    dose,minimum=delayed.common_dose([a,b])
    assert minimum==.02 and dose==.09*.02 and dose<.1*minimum
    assert delayed.common_dose([a])[0]==.01
    with pytest.raises(ValueError,match='Unmatched'):delayed.common_dose([a,dict(b,dose=.03)])


@pytest.mark.parametrize('method',['DOP853','Radau'])
def test_equilibrium_stays_fixed_for_six_units(method):
    u=np.ones((2,3));delta=np.array([[-1.,1,0],[1,-2,1],[0,1,-1]])
    path=delayed.solve(u,delta,method)
    assert path.shape==(41,2,3) and delayed.TIMES[-1]==6.
    np.testing.assert_allclose(path,1.,atol=1e-12)


def test_target_and_neighbor_separation_are_not_conflated():
    a=np.ones((4,2,3));b=a.copy();b[:,:,1]=np.exp(2.)
    d=delayed.separation(a,b,1)
    np.testing.assert_allclose(d['target_log_rms'],2.)
    assert not np.any(d['neighbor_log_rms'])
    b[:,:,0]=np.exp(1.)
    np.testing.assert_allclose(delayed.separation(a,b,1)['neighbor_log_rms'],np.sqrt(.5))
