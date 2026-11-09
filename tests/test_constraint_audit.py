from pathlib import Path
import sys
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'benchmarks/stage_response'))
import constraint_audit as a

def test_time_conversion():
    assert a.relaxation(.01,.1)['efold_hours']==10
    assert a.relaxation(.01,.1)['homogeneous_half_hours']==pytest.approx(10*np.log(2))
    with pytest.raises(ValueError):a.relaxation(0,1)

def test_monotone_scale_does_not_change_rank():
    x=np.array([[1,8],[2,5],[3,6],[4,3],[5,2],[6,1]],float)
    assert a.rho(x)==pytest.approx(a.rho(np.log(x)))
    corrected=np.log(x);corrected[:,1]+=np.arange(6)*10
    assert a.rho(corrected)!=pytest.approx(a.rho(x))

def test_degenerate_rank_is_missing():
    assert a.rho(np.ones((6,2))) is None
    assert a.rho(np.array([[1,2],[2,3]])) is None
