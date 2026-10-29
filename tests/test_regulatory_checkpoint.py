import copy
import json
import numpy as np
import pytest
import torch
from embryo.regulatory_torch import OnlineRegulatoryState,division_transfer
from embryo.regulatory_feedback_gpu import RegulatoryFeedbackGpu
from embryo.regulatory_checkpoint import (CheckpointRegulatoryGpu,pack_regulation,unpack_regulation,
                                          pack_native,unpack_native,STATS,ARRAYS,PATH_ARRAYS)
C=dict(eta=.1,theta=.5,alpha=10.,K=.9,tau_g=.1,tau_f=.1,length_squared=.4531189267839659)
tensor=lambda a:torch.tensor(a,dtype=torch.float64)


def state():
    v=tensor([1.,1.3]);g=tensor([[0.,.02],[.02,0.]])
    y=tensor([[[2.,8.],[.7,.1],[3.,6.]],[[.1,7.],[2.,.1],[2.,7.]]])
    r=OnlineRegulatoryState(0.,[10,11],v,g,y,C)
    r.advance_to(.01,v*1.001,g*.99)
    return r


def equal(a,b):
    assert a.time==b.time and a.ids==b.ids and a.c==b.c and a.events==b.events
    for k in STATS:assert getattr(a,k)==getattr(b,k)
    for k in ARRAYS:assert torch.equal(getattr(a,k),getattr(b,k)),k
    for k in PATH_ARRAYS:
        for parts in (1,2):assert torch.equal(getattr(a,k)[parts],getattr(b,k)[parts]),k


def test_regulatory_roundtrip_continuation_and_division_are_exact():
    a=state();b=unpack_regulation(pack_regulation(a),'cpu');equal(a,b)
    assert bool(a.corrections[2].any()) and bool(a.budget_corrections[2].any())
    event=dict(time=.01,parent=10,ids_before=[10,11],ids_after=[11,20,21],children=[20,21],actual_fraction=.3)
    T=division_transfer(event,'cpu');v=T@a.v;g=tensor([[0.,.02,.01],[.02,0.,.005],[.01,.005,0.]])
    for r in (a,b):r.divide(event,v,g);r.advance_to(.03,v*1.002,g*.9)
    equal(a,b)
    c=unpack_regulation(pack_regulation(a),'cpu');equal(a,c)
    for r in (a,c):r.advance_to(.04,r.v*.999,r.g*1.001)
    equal(a,c)


@pytest.mark.parametrize('key',['reg_amounts_2','reg_corrections_2','reg_budget_corrections_1','reg_initial_ligand','reg_metadata'])
def test_missing_mandatory_regulatory_state_is_rejected(key):
    data=pack_regulation(state());del data[key]
    with pytest.raises(ValueError,match='Incomplete'):unpack_regulation(data,'cpu')


@pytest.mark.parametrize('kind',['budget','dtype','ids','schema','correction','graph'])
def test_corrupt_state_is_not_silently_reinitialized(kind):
    d=pack_regulation(state())
    if kind=='budget':d['reg_initial_ligand']*=2
    elif kind=='dtype':d['reg_corrections_1']=d['reg_corrections_1'].astype(np.float32)
    elif kind=='correction':d['reg_corrections_1'][0,0,0]=1.
    elif kind=='graph':d['reg_g'][0,1]*=2
    else:
        m=json.loads(str(d['reg_metadata']));m['ids' if kind=='ids' else 'schema']=[10,10] if kind=='ids' else 999
        d['reg_metadata']=np.array(json.dumps(m))
    with pytest.raises(ValueError):unpack_regulation(d,'cpu')


def test_single_knot_native_epoch_and_end_state_checks():
    r=state();epochs=[[(r.time,r.ids.copy(),r.v.numpy(),r.g.numpy())]]
    d=pack_native(epochs);restored=unpack_native(d,1,r)
    assert restored[0][0][0:2]==epochs[0][0][0:2]
    np.testing.assert_array_equal(restored[0][0][2],r.v)
    d['native_v_0']=d['native_v_0']*1.001
    with pytest.raises(ValueError,match='end'):unpack_native(d,1,r)


def test_diagnostics_and_parent_checkpoints_cannot_be_resumed(tmp_path):
    for payload in ({'diagnostic_only':True,'phi':np.ones(2)}, {'numerical_backend':'optimized-one-generation-inheritance-v1'}):
        f=tmp_path/'bad.npz';np.savez(f,**payload)
        with pytest.raises(ValueError,match='complete regulatory checkpoint'):CheckpointRegulatoryGpu.restore(f)


def test_checkpoint_adapter_inherits_the_accepted_step():
    assert CheckpointRegulatoryGpu.step is RegulatoryFeedbackGpu.step
    assert CheckpointRegulatoryGpu._complete_division is RegulatoryFeedbackGpu._complete_division
