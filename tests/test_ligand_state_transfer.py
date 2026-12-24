"""Manufactured fixtures for block transfers; no source scientific outcomes."""
import copy

import numpy as np
import pytest

from embryo.ligand_pulse import ReceptionCue
from embryo.ligand_state_transfer import PROTOCOL, compose, interpret, plan, replay_target, solve_job
from embryo.network_formation import case, read
from test_network_formation import complex_jacobian, independent_cell


@pytest.fixture
def cfg():return read(PROTOCOL)


def source(context,n):
    v=(-1.)**np.arange(n);s=1 if context=='local' else 2
    cells=np.tile([.3+.1*s,.9-.1*s,2.+.2*s,.2+.03*s],(n,1))
    cells[:,0]+=.04*s*v;cells[:,1]-=.02*s*v
    F=.07+.003*v if context=='local' else np.array([.08])
    amount=F.sum() if context=='local' else n*F[0]
    return np.r_[cells.ravel(),F,.5,.5-(amount-n*.066)]


@pytest.mark.parametrize('c',['local','well_mixed'])
@pytest.mark.parametrize('l',['local','well_mixed'])
def test_exact_blocks_and_ligand_donor_budget_are_preserved(c,l):
    n=4;C=source(c,n);L=source(l,n);y=compose(C,c,L,l,n)
    assert np.array_equal(y[:4*n],C[:4*n])
    assert np.array_equal(y[4*n:-2],L[4*n:-2] if l=='local' else np.repeat(L[4*n],n))
    assert np.array_equal(y[-2:],L[-2:])
    assert abs(y[4*n:-2].sum()-n*.066-y[-2]+y[-1])<2e-16
    y[0]=9.;y[-1]=9.
    assert C[0]!=9. and L[-1]!=9.


@pytest.mark.parametrize('c',['local','well_mixed'])
@pytest.mark.parametrize('l',['local','well_mixed'])
def test_hybrid_rhs_and_jacobian_use_new_N_for_secretion_and_keep_exchange_conservative(cfg,c,l):
    cfg=copy.deepcopy(cfg);cfg['cells']=4;n=4
    y=compose(source(c,n),c,source(l,n),l,n);m=ReceptionCue(cfg,'local',0.);d=m.rhs(10.,y)
    assert np.allclose(m.jacobian(10.,y),complex_jacobian(lambda z:m.rhs(10.,z),y),rtol=3e-12,atol=3e-12)
    F=y[4*n:5*n];N=y[np.arange(n)*4+1];p=cfg['ligand_parameters']
    secretion=p['basal']+p['vsf']*N**p['z']/(p['Kaf']**p['z']+N**p['z'])
    g=m.g;K=np.diag(g.sum(1))-g
    assert np.allclose(d[4*n:5*n],secretion-p['kdf']*F-K@F,atol=2e-17)
    assert d[-2]==pytest.approx(secretion.sum(),abs=2e-17)
    assert d[4*n:5*n].sum()==pytest.approx(d[-2]-d[-1],abs=2e-17)
    for i in range(n):assert np.allclose(d[4*i:4*i+4],independent_cell(y[4*i:4*i+4],F[i],cfg['parameters']),atol=2e-15)


def test_changing_ligand_block_initially_changes_E_but_not_GNR_rates(cfg):
    cfg=copy.deepcopy(cfg);cfg['cells']=4;n=4;C=source('local',n);m=ReceptionCue(cfg,'local',0.)
    a=compose(C,'local',source('local',n),'local',n);b=compose(C,'local',source('well_mixed',n),'well_mixed',n)
    da=m.rhs(10.,a)[:4*n].reshape(n,4);db=m.rhs(10.,b)[:4*n].reshape(n,4)
    assert np.array_equal(da[:,:3],db[:,:3]) and np.max(abs(da[:,3]-db[:,3]))>0


def test_uniform_block_mapping_does_not_create_asymmetry(cfg):
    cfg=copy.deepcopy(cfg);cfg['cells']=4;n=4
    C=source('local',n);C[:4*n]=np.tile([.4,.8,2.2,.25],n)
    L=source('well_mixed',n);y=compose(C,'local',L,'well_mixed',n)
    d=ReceptionCue(cfg,'local',0.).rhs(10.,y)
    assert np.max(np.ptp(d[:4*n].reshape(n,4),axis=0))==0.
    assert np.ptp(d[4*n:5*n])==0.


def test_bounded_factorial_and_two_source_replays(cfg):
    tasks=plan(cfg);assert len(tasks)==len({t['key'] for t in tasks})==32
    assert sum(replay_target(t,cfg) is not None for t in tasks)==16
    assert cfg['samples']==361 and cfg['execution']['new_prefix_integrations']==0
    assert cfg['execution']['fits']==cfg['execution']['root_calls']==0


@pytest.mark.parametrize('a,b,expected',[('erased','retained','follows_intracellular_donor'),
    ('retained','erased','follows_ligand_donor'),('retained','retained','either_block_replacement_rescues'),
    ('erased','erased','both_shared_blocks_required'),('late_reoriented','retained','unclassified')])
def test_interpretation_does_not_force_one_block_story(a,b,expected):
    rows=[dict(cell_donor=c,ligand_donor=l,classification=v,variant='test',sign='plus') for c,l,v in
        [('local','local','erased'),('well_mixed','well_mixed','retained'),('local','well_mixed',a),('well_mixed','local',b)]]
    assert interpret(rows,'test','plus')==expected
    rows[0]['classification']='retained'
    assert interpret(rows,'test','plus')=='baseline_outcomes_differ'


def test_short_saved_hybrid_continuation_preserves_mapping_and_nonzero_budgets(cfg,tmp_path):
    cfg=copy.deepcopy(cfg);cfg.update(cells=4,duration=10.02,samples=5,max_step=.005)
    parent=tmp_path/'parent';(parent/'cases').mkdir(parents=True);cfg['parent_root']=str(parent)
    output=tmp_path/'new';(output/'cases').mkdir(parents=True)
    t=next(t for t in plan(cfg) if t['cell_donor']=='local' and t['ligand_donor']=='well_mixed' and t['variant']=='Radau_tighter')
    for key,context in [(t['cell_parent'],'local'),(t['ligand_parent'],'well_mixed')]:
        s=source(context,4);np.savez_compressed(parent/'cases'/f'{key}.npz',times=[0.,10.],state=[s,s],internal_state=[s,s])
    solve_job(t,cfg,output);d=case(output,t['key']);expected=compose(source('local',4),'local',source('well_mixed',4),'well_mixed',4)
    assert np.array_equal(d['initial'],expected) and np.array_equal(d['state'][0],expected)
    assert np.array_equal(d['internal_state'][0],expected)
    assert d['internal_times'][0]==10. and d['internal_times'][-1]==10.02
    assert np.array_equal(d['initial'][-2:],source('well_mixed',4)[-2:])
    assert (d['state'][-1,-2:]>d['initial'][-2:]).all()


@pytest.mark.parametrize('context,bad',[('wrong',np.zeros(22)),('local',np.zeros(3)),('local',np.full(22,np.nan))])
def test_rejects_invalid_donor_states(context,bad):
    with pytest.raises(ValueError):compose(bad,context,source('local',4),'local',4)
