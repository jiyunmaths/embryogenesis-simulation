"""Manufactured state permutations and signal-replay fixtures."""
import copy

import numpy as np
import pytest

from embryo.graph_cleavage import model
from embryo.graph_daughter_exchange import (PROTOCOL, SignalReplay, classify, distances,
    plan, prepare, reference_curve, solve_job, targets)
from embryo.network_formation import case, read, ring
from test_network_formation import complex_jacobian, independent_cell


@pytest.fixture
def cfg():
    c=copy.deepcopy(read(PROTOCOL));c.update(cells=8,parent_families=4);return c


def source(cfg):
    n=cfg['cells'];v=np.repeat((-1.)**np.arange(n//2),2);c=np.full(n,.5)
    x=np.tile([.4,.8,2.2,.25],(n,1));x+=v[:,None]*np.array([.1,-.1,.1,.02])
    q=c*(.07-.004*v);y=np.r_[x.ravel(),q,.5,.5-(q.sum()-n/2*.066)]
    return dict(state=np.array([y]),internal_state=np.array([y]),times=np.array([190.]),
        capacities=c,conductances=ring(n,2*cfg['edge_conductance']),family=np.repeat(np.arange(n//2),2))


@pytest.mark.parametrize('arm',['native','sham','crossed_live','crossed_replay'])
@pytest.mark.parametrize('sign',['plus','minus'])
def test_permutation_ancestry_site_ligand_and_activity_total_are_preserved(cfg,arm,sign):
    s=source(cfg);p=prepare(s,cfg,arm,sign);n=cfg['cells'];ids=targets(cfg,sign);origin=np.arange(n)
    if arm.startswith('crossed'):origin[ids]=origin[ids[::-1]]
    assert np.array_equal(p['origin'],origin)
    assert np.array_equal(p['family'],s['family'][origin])
    assert np.array_equal(p['state'][:4*n].reshape(n,4),s['state'][-1,:4*n].reshape(n,4)[origin])
    assert np.array_equal(p['state'][4*n:],s['state'][-1,4*n:])
    assert np.array_equal(p['capacities'],s['capacities']) and np.array_equal(p['conductances'],s['conductances'])
    assert np.allclose(p['state'][:4*n].reshape(n,4).sum(0),s['state'][-1,:4*n].reshape(n,4).sum(0),atol=1e-15)
    if arm in ('native','sham'):assert np.array_equal(p['state'],s['state'][-1])


@pytest.mark.parametrize('replay',[False,True])
def test_independent_replay_rhs_jacobian_and_unchanged_ligand_law(cfg,replay):
    s=source(cfg);p=prepare(s,cfg,'crossed_live','plus');m=model(cfg,p);y=p['state'];n=cfg['cells']
    curve=(lambda t:np.linspace(.04,.09,n)) if replay else None
    f=SignalReplay(m,p['conductances'],p['targets'],curve)
    d=f.rhs(190.,y);J=f.jacobian(190.,y)
    assert np.allclose(J,complex_jacobian(lambda z:f.rhs(190.,z),y),rtol=3e-12,atol=3e-12)
    base=m.augmented_rhs(190.,y,p['conductances'])
    assert np.array_equal(d[4*n:],base[4*n:])
    F=y[4*n:5*n]/p['capacities']
    for i in range(n):
        S=curve(190.)[i] if replay and i in p['targets'] else F[i]
        assert np.allclose(d[4*i:4*i+4],independent_cell(y[4*i:4*i+4],S,cfg['parameters']),atol=2e-15)
        if replay and i in p['targets']:assert np.max(abs(J[4*i:4*i+4,4*n+i]))==0.
    if not replay:assert np.array_equal(d,base)


def test_reference_has_native_values_to_roundoff_analytic_slopes_and_no_extrapolation(cfg):
    d=source(cfg);d['times']=np.array([190.,190.25]);d['state']=np.repeat(d['state'],2,axis=0)
    c=d['capacities'];n=cfg['cells'];curve=reference_curve(cfg,d);m=model(cfg,dict(state=d['state'][0],capacities=c))
    F=d['state'][:,4*n:5*n]/c
    assert np.allclose(curve(d['times']),F,rtol=0.,atol=2e-16)
    slope=m.augmented_rhs(190.,d['state'][0],d['conductances'])[4*n:5*n]/c
    assert np.allclose(curve(190.,1),slope,atol=2e-17)
    assert np.isnan(curve(189.)).all() and np.isnan(curve(191.)).all()


def test_swap_produces_opposite_profile_neighbors_and_is_its_own_inverse(cfg):
    s=source(cfg);p=prepare(s,cfg,'crossed_live','plus');n=cfg['cells'];x=p['state'][:4*n].reshape(n,4)
    for i in p['targets']:
        neighbors=np.flatnonzero(p['conductances'][i]>0)
        assert np.all((x[neighbors,0]-.4)*(x[i,0]-.4)<0)
        assert np.all((x[neighbors,1]-.8)*(x[i,1]-.8)<0)
    again=dict(s,state=np.array([p['state']]))
    assert np.array_equal(prepare(again,cfg,'crossed_live','plus')['state'],s['state'][0])


def test_distances_are_scaled_symmetric_and_do_not_force_an_identity():
    B=np.array([2.,4.,6.,1.]);d=np.zeros((3,4));r=np.tile(B,(3,1));current=.2*r
    D,R,margin=distances(current,d,r,B)
    assert np.allclose(D,.2) and np.allclose(R,.8) and np.allclose(margin,.6)
    late=np.array([False,True,True]);assert classify(margin,late,.01)=='donor_nearer'
    assert classify(-margin,late,.01)=='recipient_nearer'
    assert classify(np.array([1.,.02,-.02]),late,.01)=='mixed_or_unresolved'
    assert classify(np.full(3,.001),late,.01)=='mixed_or_unresolved'


def test_native_stage_precedes_24_dependent_paths_with_rotation(cfg):
    a,b=plan(cfg,'native'),plan(cfg,'dependent')
    assert len(a)==8 and len(b)==24 and len({t['key'] for t in a+b})==32
    assert all(t['native'] in {u['key'] for u in a} for t in b)
    assert np.array_equal(targets(cfg,'minus'),(targets(cfg,'plus')+2)%cfg['cells'])


def test_short_native_and_sham_are_bitwise_identical(cfg,tmp_path):
    cfg=copy.deepcopy(cfg);cfg.update(duration=190.02,samples=5,max_step=.005)
    parent=tmp_path/'parent';(parent/'cases').mkdir(parents=True);cfg['parent_root']=str(parent)
    output=tmp_path/'new';(output/'cases').mkdir(parents=True)
    a=next(t for t in plan(cfg,'native') if t['variant']=='Radau_tighter' and t['sign']=='plus')
    b=next(t for t in plan(cfg,'dependent') if t['arm']=='sham' and t['variant']=='Radau_tighter' and t['sign']=='plus')
    np.savez_compressed(parent/'cases'/f"{a['parent']}.npz",**source(cfg))
    solve_job(a,cfg,output);solve_job(b,cfg,output);x,y=case(output,a['key']),case(output,b['key'])
    for k in ['times','state','internal_times','internal_state','perceived_signal']:assert np.array_equal(x[k],y[k])
    replay=next(t for t in plan(cfg,'dependent') if t['arm']=='crossed_replay' and t['variant']=='Radau_tighter' and t['sign']=='plus')
    solve_job(replay,cfg,output);z=case(output,replay['key']);ids=targets(cfg,'plus')
    assert np.allclose(z['perceived_signal'][:,ids],reference_curve(cfg,x)(z['times'])[:,ids],atol=1e-16)
    assert np.array_equal(z['initial'][4*cfg['cells']:],source(cfg)['state'][0,4*cfg['cells']:])


def test_rejects_unequal_target_capacities(cfg):
    s=source(cfg);s['capacities'][1]=.4
    with pytest.raises(ValueError):prepare(s,cfg,'crossed_live','plus')
