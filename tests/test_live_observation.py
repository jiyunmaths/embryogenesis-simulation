from pathlib import Path
import sys
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'benchmarks/stage_response'))
from live_observation import mean_fluorescence,relative_forecast,partition_nuclear_pool


def test_affine_relative_map_with_prewindow_median():
    pre=np.array([1.,4.,2.,3.]);future=np.array([2.,5.]);gain=17.;background=9.
    B=np.median(background+gain*pre)
    predicted=relative_forecast(future,np.median(pre),B,background/B)
    np.testing.assert_allclose(predicted,background+gain*future,rtol=0,atol=1e-12)
    assert np.median(pre)!=pre[-1]


def test_gain_cancels_but_background_does_not():
    for gain in [1.,50.]:
        y=mean_fluorescence([2.,3.],1.,gain)
        assert y[1]/y[0]-1==.5
    y=mean_fluorescence([2.,3.],1.,1.,2.)
    assert y[1]/y[0]-1==.25


def test_equal_concentration_partition_and_amount_conservation():
    q,v=partition_nuclear_pool(20.,10.,.3,.3)
    assert q.sum()==20 and v.sum()==10
    np.testing.assert_allclose(mean_fluorescence(q,v,3.,1.),[7.,7.])


def test_unequal_partition_can_change_concentration():
    q,v=partition_nuclear_pool(20.,10.,.5,.25)
    np.testing.assert_allclose(q/v,[4.,4/3])


def test_steady_state_is_constant_baseline():
    np.testing.assert_array_equal(relative_forecast([2.,2.],2.,100.,.4),[100.,100.])


@pytest.mark.parametrize('args',[(1,0,1,0),(-1,1,1,0),(1,1,0,0),(1,1,1,-1),(np.nan,1,1,0)])
def test_bad_measurement_inputs(args):
    with pytest.raises(ValueError):mean_fluorescence(*args)


@pytest.mark.parametrize('args',[(1,0,1,0),(1,1,0,0),(1,1,1,1),(1,1,1,-.1)])
def test_bad_relative_inputs(args):
    with pytest.raises(ValueError):relative_forecast(*args)


def test_bad_partition():
    with pytest.raises(ValueError):partition_nuclear_pool(1,1,1,.5)
