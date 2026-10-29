import numpy as np
import pytest
import torch
from embryo.fresh_moving_neighbors import scaled_conductance, WithdrawalGpu
from embryo.development_gpu import DevelopmentGpu
from embryo.fresh_finite_neighbors import target_transport

@pytest.mark.parametrize('scale', [0., .01, .604, 1.])
def test_conservative_live_modulation(scale):
    g = torch.tensor([[0.,2.,3.],[2.,0.,4.],[3.,4.,0.]], dtype=torch.float64)
    v = torch.tensor([.2,.7,1.3], dtype=torch.float64)
    original = g.clone()
    modified = scaled_conductance(g, 1, scale)
    delta = (modified-torch.diag(modified.sum(1)))/v[:,None]
    raw = (g-torch.diag(g.sum(1)))/v[:,None]
    np.testing.assert_allclose(delta, target_transport(raw.numpy(),1,scale), atol=1e-14)
    np.testing.assert_allclose(v.numpy()@delta.numpy(),0,atol=1e-14)
    np.testing.assert_allclose(delta.sum(1),0,atol=1e-14)
    assert torch.equal(g, original)
    assert modified[0,2] == g[0,2]


def test_live_schedule_preserves_polarity_contacts_and_uses_elapsed_time(monkeypatch):
    g=torch.tensor([[0.,2.],[2.,0.]],dtype=torch.float64)
    contact=g+1; normalized=g-2*torch.eye(2,dtype=torch.float64)
    monkeypatch.setattr(DevelopmentGpu,'matrices',lambda self:(contact,None,normalized,g))
    sim=object.__new__(WithdrawalGpu)
    sim.ids=np.array([15,26]); sim.geometry=torch.tensor([[.2],[.8]],dtype=torch.float64)
    sim.time=263.; sim.withdrawal=dict(cell_id=26,origin=258.,duration=10.,final_scale=.01)
    c,d,p,out=sim.matrices()
    assert c is contact and p is normalized
    torch.testing.assert_close(out,g*.505)
    sim.time=270.
    torch.testing.assert_close(sim.matrices()[3],g*.01)


def test_reject_invalid_scale():
    with pytest.raises(ValueError):scaled_conductance(torch.eye(2),0,1.1)
