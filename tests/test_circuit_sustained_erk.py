import numpy as np

from benchmarks.stage_response.circuit_sustained_erk import cell_features
from benchmarks.stage_response.sustained_erk_gata6 import forecast


def test_unclassified_circuit_cells_contribute_to_the_frame_median():
    # The unclassified cell lies in between the two endpoint-positive cells.
    states = np.zeros((14,1,4,4))
    states[:,:,:,3] = [.1,.3,.6,.9]
    states[:,:,:,0] = [.02,.8,.1,.5]
    states[:,:,:,1] = [.9,.01,.1,.5]
    states[-1,0,:,3] = [1.,.8,.4,0.]  # Fixation ERK cannot enter the features.
    rows = cell_features(states,np.ones(4),'strict')
    assert [r['truth'] for r in rows]==['EPI','PrE','unclassified','DP']
    assert [r['early'] for r in rows]==[-.75,-.25,.25,.75]
    assert [r['duration'] for r in rows]==[0.,0.,60.,60.]


def test_single_age_uses_one_intercept_and_balanced_prior():
    y = np.array([1,1,1,0,0])
    train = np.array([True,True,True,True,False])
    p = forecast(np.zeros(len(y),int),np.empty((len(y),0)),y,np.ones(len(y)),train,n_stages=1)
    np.testing.assert_allclose(p,[3.5/5],rtol=1e-7)
