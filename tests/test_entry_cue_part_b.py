from types import SimpleNamespace
import numpy as np
import torch
from embryo.entry_cue_gpu import ARMS, EntryCueGpu, cleavage_frame, cue_amounts, division_normal
from benchmarks.stage_response.entry_cue_part_b import score_anchor


def test_covariant_planes_for_spherical_and_elongated_mothers():
    aligned = cleavage_frame('aligned')
    rotated = cleavage_frame('oblique')
    np.testing.assert_allclose(rotated @ rotated.T, np.eye(3), atol=1e-14)
    for tensor in (np.eye(3), np.diag([3., 1., 3.]), np.diag([3., 1., 1.])):
        for gen in range(5):
            a = division_normal(gen, aligned, tensor, .03)
            b = division_normal(gen, rotated, rotated.T @ tensor @ rotated, .03)
            np.testing.assert_allclose(b, a @ rotated, atol=1e-12)
            if gen:
                assert abs(a @ tensor @ a - np.max(np.diag(tensor))) < 1e-12


def test_compensated_entry_preserves_control_and_swaps_only_N():
    amounts = torch.tensor([[[1.1,.9],[.8,.6],[.07,.08]]]*len(ARMS),dtype=torch.float64)
    old = amounts.clone()
    correction = torch.zeros_like(old)
    assert cue_amounts(amounts,correction,[12,11],[11,12]) < 1e-14
    assert torch.equal(amounts[0],old[0]) and torch.equal(amounts[:,1:],old[:,1:])
    for i,(eps,side) in enumerate(ARMS):
        np.testing.assert_allclose((amounts[i,0]-old[i,0]).numpy(),[-eps*side,eps*side],atol=1e-15)


def test_generation_barrier_waits_for_other_mother():
    pending = {3: {'start': 1.}, 4: {'start': 1.}}
    fake=SimpleNamespace(host=SimpleNamespace(divisions=pending),ids=np.array([3,4]), time=2.,
                         config=SimpleNamespace(cytokinesis_duration=.9), addresses={3:'0',4:'1'})
    checked=[]
    def ready(i,event):
        checked.append(i)
        return object() if i==0 else None
    fake._ready=ready
    EntryCueGpu._finish_divisions(fake)
    assert checked==[0,1] and list(pending)==[3,4]


def test_reversal_requires_two_opposite_high_profiles():
    chem=dict(alpha=10.,K=.9,tau_g=.1,tau_f=.1)
    y=np.ones((len(ARMS),3,32))
    y[1,0,:16]=10.;y[1,1,:16]=.01
    y[2,0,16:]=10.;y[2,1,16:]=.01
    addresses=[format(i,'05b') for i in range(32)]
    r=score_anchor(24.,addresses,y,chem)['reversal']['1e-06']
    assert r==dict(direct_flips=32,any_change=32,receiving_lineage_N=True,donating_lineage_G=True)
    y[2,0,0]=5.
    assert score_anchor(24.,addresses,y,chem)['reversal']['1e-06']['direct_flips']==31
