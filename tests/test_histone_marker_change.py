import numpy as np
from benchmarks.stage_response.histone_marker_change import adjusted_folds, fraction, ratios, founder_means


def test_common_gain_drops_out_and_specific_marker_change_remains():
    markers=np.array([[2.,2.],[4.,2.]])
    h=np.array([2.,2.])
    np.testing.assert_allclose(adjusted_folds(markers,h),[[1,1],[2,1]])
    assert fraction(markers,np.array([1.,.5]),1.5)==1.
    assert fraction(adjusted_folds(markers,h),np.array([1.,.5]),1.5)==0.
    np.testing.assert_allclose(adjusted_folds(markers,h,reference=2.),markers)


def test_matched_window_rejects_missing_and_low_histone():
    x=np.full((3,17,3),50.)
    x[:,-3:,:2]*=2
    x[0,0:2,2]=np.nan
    x[1,-3:,2]=1.
    w,fold,h=ratios(x,np.zeros(2),np.ones(2),0.,2.,True)
    assert w.tolist()==[False,False,True]
    np.testing.assert_allclose(fold[2],[2.,2.])
    assert h[2]==1.
    assert ratios(x,np.zeros(2),np.ones(2),0.,2.,False)[0].all()


def test_founder_averaging_uses_the_weight_of_each_branch():
    out=founder_means([{'founder':'a'},{'founder':'a'},{'founder':'b'}],np.ones(3,bool),
                      np.array([.5,.25,1.]),np.array([0.,3.,5.]))
    assert out=={'a':1.,'b':5.}
