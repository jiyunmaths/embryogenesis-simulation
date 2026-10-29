import numpy as np
import pytest
from embryo.crossed_state_response import transplant,contrasts

def test_transfer_and_sham():
 u=np.array([[1.,2.],[3.,4.]]);d=u*2;v=np.array([2.,3.]);out,amount=transplant(u,d,0,1,v)
 np.testing.assert_array_equal(out,[[4.,2.],[8.,4.]])
 np.testing.assert_array_equal(amount,[[6.,0.],[10.,0.]])
 np.testing.assert_array_equal(u,[[1.,2.],[3.,4.]])
 sham,change=transplant(u,u,0,0,v);np.testing.assert_array_equal(sham,u);assert not change.any()

@pytest.mark.parametrize('bad',[0.,-1.,np.nan,np.inf])
def test_invalid_transfer(bad):
 u=np.ones((2,2));d=u.copy();d[0,0]=bad
 with pytest.raises(ValueError):transplant(u,d,0,0,np.ones(2))

def test_factorial_separates_state_context_and_interaction():
 w={(c,s):np.ones((3,2))*(2*(c=='high')+3*(s=='high')+5*(c==s=='high')) for c in ['low','high'] for s in ['low','high']}
 e=contrasts(w)
 for name,value in [('state_in_low',3),('state_in_high',8),('context_at_low',2),('context_at_high',7),('interaction',5)]:np.testing.assert_array_equal(e[name],np.full((3,2),value))
