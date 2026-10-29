import numpy as np
import pytest
from embryo.moving_equal_amount_response import add_amount,delivered_amount,moving_waveform,rms,ROOT
@pytest.mark.parametrize('dose',[-1e-6,1e-6])
def test_pulse_preserves_other_corrections(dose):
 u=np.ones((2,3));e=np.full_like(u,1e-17);v=np.array([1.,2.,3.]);a,b=add_amount(u,e,1,dose,v[1]);d=delivered_amount(u,e,a,b,v);expected=np.zeros_like(u);expected[0,1]=dose
 np.testing.assert_allclose(d,expected,rtol=1e-10,atol=1e-20);np.testing.assert_array_equal(a[:,[0,2]],u[:,[0,2]]);np.testing.assert_array_equal(b[:,[0,2]],e[:,[0,2]]);assert b[1,1]==e[1,1]
def test_variable_volume_amount_response():
 c=np.ones((2,2,3));x=c.copy();vc=np.ones((2,3));v=vc.copy();v[1,1]=2
 w=moving_waveform(x,c,v,vc,1,.1);np.testing.assert_allclose(w,[[0,0],[10,10]])
def test_dilution_without_amount_change():
 c=np.ones((2,2,3));x=c.copy();vc=np.ones((2,3));v=vc.copy();v[1,1]=2;x[1,:,1]=.5
 np.testing.assert_array_equal(moving_waveform(x,c,v,vc,1,.1),0)
def test_positive_and_negative_initial_unit():
 for Q in [-.1,.1]:
  c=np.ones((1,2,3));x=c.copy();x[0,0,1]+=Q/2;v=np.full((1,3),2.)
  np.testing.assert_allclose(moving_waveform(x,c,v,v,1,Q),[[np.sign(Q),0]],atol=1e-14)
def test_reject_zero_dose():
 with pytest.raises(ValueError):moving_waveform(np.ones((1,2,3)),np.ones((1,2,3)),np.ones((1,3)),np.ones((1,3)),1,0)
def test_negative_pulse_rejected():
 with pytest.raises(ValueError):add_amount(np.ones((2,3)),np.zeros((2,3)),1,-2.,1.)
def test_new_storage():assert str(ROOT).startswith('/mnt/data4/Documents/Python/embryogenesis-simulation/output/')
def test_rms():assert rms(np.ones((3,2))*2,np.array([0.,.1,3.]))==2.
