"""Manufactured occupancy-limit fixtures; no assumed scientific switching."""
import copy

import numpy as np
import pytest

from embryo.graph_cleavage import model
from embryo.network_formation import case, read
from embryo.opposing_input_control import PROTOCOL, OccupancyControl, plan, prepare, solve_job, switching
from test_graph_daughter_exchange import source
from test_network_formation import complex_jacobian


@pytest.fixture
def cfg():
    c=copy.deepcopy(read(PROTOCOL));c.update(cells=8,parent_families=4);return c


@pytest.mark.parametrize('arm',['native','sham','bounded_opposing','saturated_opposing'])
def test_inputs_follow_attributes_without_state_amount_or_budget_reset(cfg,arm):
    s=source(cfg);p=prepare(s,cfg,arm,'plus');n=cfg['cells']
    assert np.array_equal(p['state'],s['state'][-1])
    assert np.array_equal(p['capacities'],s['capacities']) and np.array_equal(p['family'],s['family'])
    assert np.array_equal(p['conductances'],s['conductances'])
    if arm in ('native','sham'):assert len(p['forced_sites'])==0
    else:
        G=p['state'][np.arange(n)*4];ids=p['forced_sites']
        assert p['forced_u'][np.argmax(G[ids])]==0.
        assert p['forced_u'][np.argmin(G[ids])]==(1. if arm=='saturated_opposing' else p['bounded_high_u'])


@pytest.mark.parametrize('u',[0.,.37,1.])
def test_occupancy_rhs_jacobian_and_amount_law_match_independent_expressions(cfg,u):
    p=prepare(source(cfg),cfg,'native','plus');m=model(cfg,p);y=p['state'];ids=np.array([1,2]);f=OccupancyControl(m,p['conductances'],ids,[u,u])
    d=f.rhs(190.,y);base=m.augmented_rhs(190.,y,p['conductances']);n=cfg['cells'];par=cfg['parameters']
    assert np.allclose(f.jacobian(190.,y),complex_jacobian(lambda z:f.rhs(190.,z),y),rtol=3e-12,atol=3e-12)
    mask=np.ones(len(y),bool);mask[4*ids+3]=False
    assert np.array_equal(d[mask],base[mask])
    for i in ids:
        R,E=y[4*i+2:4*i+4]
        expected=par['va']*R*u*(1-E)/(par['Ka']+1-E)-par['vin']*E/(par['Ki']+E)
        assert d[4*i+3]==pytest.approx(expected,abs=2e-15)
        assert f.jacobian(190.,y)[4*i+3,4*n+i]==0.
    assert d[4*n:5*n].sum()==pytest.approx(d[-2]-d[-1],abs=2e-17)


@pytest.mark.parametrize('signal',[0.,.05,1.,100.])
def test_finite_signal_equivalence_and_saturation_limit(cfg,signal):
    p=prepare(source(cfg),cfg,'native','plus');m=model(cfg,p);y=p['state'];Kd=cfg['parameters']['Kd'];u=signal/(Kd+signal)
    f=OccupancyControl(m,p['conductances'],[1],[u]);expected=m.cell.rhs(y[4:8],signal)[3]
    assert f.rhs(190.,y)[7]==pytest.approx(expected,abs=2e-14)
    maximum=OccupancyControl(m,p['conductances'],[1],[1.]).rhs(190.,y)[7]
    assert maximum>=f.rhs(190.,y)[7]-2e-14
    assert m.cell.rhs(y[4:8],1e12)[3]==pytest.approx(maximum,abs=1e-9)


@pytest.mark.parametrize('mode,expected',[('opposite','qualified_switch'),('markers','marker_only'),
    ('profile','profile_only'),('original','not_qualified')])
def test_qualified_switch_requires_both_gene_inversion_and_full_profile_nearness(mode,expected):
    original=np.tile([.8,.2,0.,0.],(3,1));opposite=np.tile([.2,.8,1.,1.],(3,1));current=original.copy()
    if mode=='opposite':current=opposite.copy()
    if mode=='markers':current[:,:2]=opposite[:,:2]
    if mode=='profile':current[:,2:]=opposite[:,2:]
    o=switching(current,original,opposite,np.ones(4),np.array([False,True,True]),.01,.01)
    assert o['classification']==expected
    if mode=='opposite':
        current[-1]=original[-1]
        assert not switching(current,original,opposite,np.ones(4),np.array([False,True,True]),.01,.01)['qualified_switch']


def test_design_has_only_two_predefined_limits_and_no_withdrawal(cfg):
    assert len(plan(cfg))==32 and len({t['key'] for t in plan(cfg)})==32
    assert cfg['start_time']==190. and cfg['duration']==280. and cfg['samples']==361
    assert cfg['arms']==['native','sham','bounded_opposing','saturated_opposing']
    assert cfg['execution']['new_prefix_integrations']==cfg['execution']['root_calls']==cfg['execution']['fits']==0


def test_short_native_sham_and_forced_runs_preserve_source_and_record_finite_inputs(cfg,tmp_path):
    cfg=copy.deepcopy(cfg);cfg.update(duration=190.02,samples=5,max_step=.005)
    parent=tmp_path/'parent';(parent/'cases').mkdir(parents=True);cfg['source_root']=str(parent)
    output=tmp_path/'new';(output/'cases').mkdir(parents=True)
    tasks=[t for t in plan(cfg) if t['sign']=='plus' and t['variant']=='Radau_tighter']
    np.savez_compressed(parent/'cases'/f"{tasks[0]['parent']}.npz",**source(cfg))
    for t in tasks:
        solve_job(t,cfg,output);d=case(output,t['key'])
        assert np.array_equal(d['initial'],source(cfg)['state'][-1])
        assert np.array_equal(d['state'][0],d['initial']) and np.array_equal(d['internal_state'][0],d['initial'])
        assert np.isfinite(d['input_occupancy']).all() and (d['input_occupancy']>=0).all() and (d['input_occupancy']<=1).all()
        if t['arm']=='saturated_opposing':assert set(d['forced_u'])=={0.,1.}
    a,b=[case(output,t['key']) for t in tasks[:2]]
    for k in ['times','state','internal_times','internal_state','input_occupancy']:assert np.array_equal(a[k],b[k])


def test_rejects_invalid_occupancy_and_degenerate_source_profiles(cfg):
    p=prepare(source(cfg),cfg,'native','plus');m=model(cfg,p)
    for u in [-.1,1.1,float('nan')]:
        with pytest.raises(ValueError):OccupancyControl(m,p['conductances'],[1],[u])
    s=source(cfg);s['state'][0,:4*cfg['cells']]=np.tile([.4,.8,2.2,.25],cfg['cells'])
    with pytest.raises(ValueError):prepare(s,cfg,'saturated_opposing','plus')
