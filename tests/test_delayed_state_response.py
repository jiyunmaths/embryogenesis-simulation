import numpy as np
import pytest
from embryo.delayed_state_response import challenge_state

def test_full_tissue_endpoint_is_copied():
 path=np.ones((161,2,16));path[-1]=np.arange(32).reshape(2,16)+1
 out=challenge_state(path);np.testing.assert_array_equal(out,path[-1]);out[0,0]=999;assert path[-1,0,0]==1

@pytest.mark.parametrize('bad',[np.ones((160,2,16)),np.zeros((161,2,16)),np.full((161,2,16),np.nan)])
def test_invalid_path(bad):
 with pytest.raises(ValueError):challenge_state(bad)
