import numpy as np
import pytest
from embryo.equal_amount_state_response import amount_pulse,waveform,rms
from embryo.output_paths import study_output
@pytest.mark.parametrize('dose',[-.01,.01])
def test_same_amount_different_volumes(dose):
 for v in [np.ones(3),np.full(3,2.)]:
  u=np.ones((2,3));x,d=amount_pulse(u,v,1,dose)
  assert abs(d-dose)<1e-15
  np.testing.assert_array_equal(x[:,[0,2]],u[:,[0,2]]);assert x[1,1]==1
@pytest.mark.parametrize('dose',[-.1,.1])
def test_amount_waveform_initial_unit(dose):
 u=np.ones((2,3));v=np.array([1.,2.,3.]);x,_=amount_pulse(u,v,1,dose)
 w=waveform(x[None],u[None],v[1],1,dose)
 np.testing.assert_allclose(w,[[np.sign(dose),0]],atol=1e-14)
def test_reject_nonpositive():
 with pytest.raises(ValueError):amount_pulse(np.ones((2,3)),np.ones(3),0,-2.)
def test_control_unchanged():
 u=np.ones((2,3));x,d=amount_pulse(u,np.ones(3),0,0);np.testing.assert_array_equal(u,x);assert d==0
@pytest.mark.parametrize('name',['../old','a/b','..',''])
def test_output_name_guard(name):
 with pytest.raises(ValueError):study_output(name)
def test_destination(monkeypatch):
 monkeypatch.delenv('EMBRYO_SIMULATION_OUTPUT',raising=False)
 assert str(study_output('test'))=='/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/test'
def test_rms():assert rms(np.ones((3,2))*2,np.array([0.,.1,3.]))==2
