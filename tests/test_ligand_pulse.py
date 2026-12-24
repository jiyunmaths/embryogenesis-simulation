"""Manufactured fixtures for piecewise reception, not scientific outcomes."""
import copy

import numpy as np
import pytest

from embryo.ligand_pulse import (PROTOCOL, ReceptionCue, metrics, plan,
    solve_segment, trajectory)
from embryo.network_formation import cell_fields, initial, read
from embryo.tristable import EndogenousPairCircuit
from test_network_formation import complex_jacobian, independent_cell


@pytest.fixture
def cfg():
    return read(PROTOCOL)


@pytest.mark.parametrize('context',['local','well_mixed'])
@pytest.mark.parametrize('a',[0.,.03,-.03])
def test_independent_rhs_complex_jacobian_and_unmodified_budget(cfg,context,a):
    cfg=copy.deepcopy(cfg);cfg['cells']=4
    m=ReceptionCue(cfg,context,a)
    x=np.array([[.4,.8,2.2,.25],[.5,.7,2.3,.28],[.3,.9,1.9,.22],[.6,.6,2.5,.3]])
    F=np.linspace(.04,.09,4) if context=='local' else np.array([.07])
    y=np.r_[x.ravel(),F,.4,.2]
    d=m.rhs(0,y)
    for i in range(4):
        signal=(1+a*(-1)**i)*F[i if context=='local' else 0]
        assert np.allclose(d[4*i:4*i+4],independent_cell(x[i],signal,cfg['parameters']),atol=2e-15)
    assert np.allclose(m.jacobian(0,y),complex_jacobian(lambda z:m.rhs(0,z),y),rtol=3e-12,atol=3e-12)
    base=m.base.augmented_rhs(0,y,m.g) if context=='local' else m.base.augmented_rhs(0,y)
    assert np.array_equal(d[16:],base[16:])
    amount_rate=d[16:20].sum() if context=='local' else 4*d[16]
    assert amount_rate==pytest.approx(d[-2]-d[-1],abs=2e-16)
    if a==0:
        J=m.base.augmented_jacobian(0,y,m.g) if context=='local' else m.base.augmented_jacobian(0,y)
        assert np.array_equal(d,base) and np.array_equal(m.jacobian(0,y),J)


@pytest.mark.parametrize('a',[.03,-.03])
def test_two_alternating_groups_exactly_reduce_to_source_pair(cfg,a):
    cfg=copy.deepcopy(cfg);cfg['cells']=4
    m=ReceptionCue(cfg,'well_mixed',a)
    pair=EndogenousPairCircuit(cfg['parameters'],cfg['ligand_parameters'],-a)
    y=np.array([.4,.8,2.2,.25,.5,.7,2.3,.28,.07])
    lift=lambda z:np.r_[np.tile(z[:8],2),z[8],0.,0.]
    d=m.rhs(0,lift(y));expected=pair.rhs(y)
    assert np.allclose(d[:8],expected[:8],atol=2e-15)
    assert d[16]==pytest.approx(expected[8],abs=2e-16)


@pytest.mark.parametrize('context',['local','well_mixed'])
def test_opposite_cues_are_one_cell_rotations_and_have_uniform_starts(cfg,context):
    y=initial(cfg,context,'uniform');n=cfg['cells']
    assert np.max(np.ptp(y[:4*n].reshape(n,4),axis=0))==0
    a=ReceptionCue(cfg,context,.03).rhs(0,y)
    b=ReceptionCue(cfg,context,-.03).rhs(0,y)
    assert np.array_equal(np.roll(a[:4*n].reshape(n,4),1,axis=0).ravel(),b[:4*n])
    assert np.array_equal(a[4*n:],b[4*n:])


def test_budget_and_segment_dependencies_are_bounded(cfg):
    p=plan(cfg,'prefix');q=plan(cfg,'suffix')
    assert len(p)==24 and len(q)==40
    assert len({t['key'] for t in p+q})==64
    for t in p:
        children=[u for u in q if u['parent']==t['key']]
        assert len(children)==(1 if t['amplitude']==0 else 2)
    assert cfg['cue']['end']==10 and cfg['duration']==100
    assert cfg['execution']['fits']==cfg['execution']['root_calls']==0


def test_exact_forks_and_piecewise_stop_with_continuous_budgets(cfg,tmp_path):
    cfg=copy.deepcopy(cfg);cfg.update(cells=4,duration=.02,max_step=.005)
    cfg['cue']['end']=.01
    cfg['variants']={'test':dict(method='Radau',rtol=1e-10,atol=1e-12)}
    cfg['execution']['prefix_integrations']=6;cfg['execution']['suffix_integrations']=10
    (tmp_path/'cases').mkdir()
    parent=[t for t in plan(cfg,'prefix') if t['context']=='local' and t['amplitude']>0][0]
    solve_segment(parent,cfg,tmp_path)
    children=[t for t in plan(cfg,'suffix') if t['parent']==parent['key']]
    for t in children:solve_segment(t,cfg,tmp_path)
    with np.load(tmp_path/'cases'/f"{parent['key']}.npz") as p:
        endpoint=p['state'][-1].copy()
    assert (endpoint[-2:]>0).all()
    for t in children:
        with np.load(tmp_path/'cases'/f"{t['key']}.npz") as q:
            assert np.array_equal(q['initial'],endpoint)
            assert np.array_equal(q['state'][0],endpoint)
            assert np.array_equal(q['internal_state'][0],endpoint)
        d=trajectory(tmp_path,t)
        assert np.count_nonzero(d['times']==.01)==1
        assert np.array_equal(d['times'],np.linspace(0,.02,5))


def manufactured(cfg,kind):
    n=cfg['cells'];times=np.array([0.,10.,80.,100.])
    x=np.tile([.4,.8,2.,.2],(4,n,1));v=(-1.)**np.arange(n)
    for i in range(1,4):
        if kind=='delayed' and i==1:continue
        if kind=='erased' and i>1:continue
        if kind=='unformed':continue
        sign=-1 if kind=='reoriented' and i>1 else 1
        x[i,:,0]+=.1*sign*v;x[i,:,1]-=.1*sign*v
    return dict(times=times,state=np.c_[x.reshape(4,-1),np.full(4,.066),np.zeros((4,2))])


@pytest.mark.parametrize('kind,expected',[('retained','retained'),('delayed','delayed_formation'),
    ('erased','erased'),('unformed','not_established'),('reoriented','late_reoriented')])
def test_retention_requires_a_resolved_split_at_withdrawal_and_same_orientation(cfg,kind,expected):
    outcome=metrics(manufactured(cfg,kind),'well_mixed',cfg)
    assert outcome['classification']==expected
    assert outcome['final_ligand_range']==0


def test_invalid_reception_rejected(cfg):
    for a in [1.,-1.,float('nan')]:
        with pytest.raises(ValueError):ReceptionCue(cfg,'local',a)
