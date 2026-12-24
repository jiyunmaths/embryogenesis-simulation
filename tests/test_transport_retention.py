"""Manufactured tests of common-state mapping; no scientific endpoint checks."""
import copy

import numpy as np
import pytest

from embryo.ligand_pulse import ReceptionCue
from embryo.network_formation import case, cell_fields, read
from embryo.transport_retention import PROTOCOL, map_shared, plan, solve_job
from test_network_formation import complex_jacobian, independent_cell


@pytest.fixture
def cfg():return read(PROTOCOL)


def source_state(n):
    cells=np.tile([.4,.8,2.2,.25],(n,1))
    cells[:,0]+=.1*((-1.)**np.arange(n));cells[:,1]-=.1*((-1.)**np.arange(n))
    return np.r_[cells.ravel(),.07,.03,.014]


@pytest.mark.parametrize('n',[4,16])
def test_mapping_preserves_cell_profiles_uniform_inputs_total_amount_and_budgets(n):
    source=source_state(n);shared=map_shared(source,'well_mixed',n);local=map_shared(source,'local',n)
    assert np.array_equal(shared,source)
    assert np.array_equal(local[:4*n],source[:4*n])
    assert np.array_equal(local[-2:],source[-2:])
    assert np.array_equal(cell_fields(local,'local',n),cell_fields(shared,'well_mixed',n))
    assert local[4*n:5*n].sum()==n*source[4*n]
    shared[0]=9.;local[0]=8.
    assert source[0]==.5


@pytest.mark.parametrize('context',['local','well_mixed'])
def test_common_state_rhs_and_analytic_jacobian_match_independent_equations(cfg,context):
    cfg=copy.deepcopy(cfg);cfg['cells']=4
    y=map_shared(source_state(4),context,4);m=ReceptionCue(cfg,context,0.)
    d=m.rhs(10.,y)
    for i in range(4):
        assert np.allclose(d[4*i:4*i+4],independent_cell(y[4*i:4*i+4],.07,cfg['parameters']),atol=2e-15)
    assert np.allclose(m.jacobian(10.,y),complex_jacobian(lambda z:m.rhs(10.,z),y),rtol=3e-12,atol=3e-12)


def test_initial_cell_rhs_and_mean_pool_rate_match_but_local_secretion_can_differ(cfg):
    cfg=copy.deepcopy(cfg);cfg['cells']=4;n=4;source=source_state(n)
    l=ReceptionCue(cfg,'local',0.);s=ReceptionCue(cfg,'well_mixed',0.)
    dl=l.rhs(10.,map_shared(source,'local',n));ds=s.rhs(10.,source)
    assert np.array_equal(dl[:4*n],ds[:4*n])
    assert dl[4*n:5*n].mean()==pytest.approx(ds[4*n],abs=1e-17)
    assert np.array_equal(dl[-2:],ds[-2:])
    assert np.ptp(dl[4*n:5*n])>0
    # Conservative exchange redistributes ligand without changing total amount.
    assert dl[4*n:5*n].sum()==pytest.approx(dl[-2]-dl[-1],abs=2e-17)


def test_design_is_twenty_four_post_cue_continuations_without_new_prefixes(cfg):
    tasks=plan(cfg)
    assert len(tasks)==len({t['key'] for t in tasks})==24
    assert all(t['parent'].startswith('well_mixed-') for t in tasks)
    assert cfg['start_time']==10 and cfg['duration']==100
    assert cfg['execution']['new_prefix_integrations']==cfg['execution']['root_calls']==cfg['execution']['fits']==0
    for context in cfg['contexts']:
        assert sum(t['context']==context for t in tasks)==12


def test_short_continuations_preserve_identical_saved_state_and_cumulative_budgets(cfg,tmp_path):
    cfg=copy.deepcopy(cfg);cfg.update(cells=4,duration=10.02,max_step=.005,observation_interval=.005)
    source=source_state(4);parent=tmp_path/'parent';(parent/'cases').mkdir(parents=True)
    cfg['parent_root']=str(parent);out=tmp_path/'new';(out/'cases').mkdir(parents=True)
    tasks=[t for t in plan(cfg) if t['start']=='plus' and t['variant']=='Radau_tighter']
    key=tasks[0]['parent']
    np.savez_compressed(parent/'cases'/f'{key}.npz',times=[0.,10.],state=np.array([source,source]),internal_state=np.array([source,source]))
    for t in tasks:
        solve_job(t,cfg,out);d=case(out,t['key']);expected=map_shared(source,t['context'],4)
        for field in ('initial','source_initial'):
            assert np.array_equal(d[field],expected if field=='initial' else source)
        assert np.array_equal(d['state'][0],expected) and np.array_equal(d['internal_state'][0],expected)
        assert d['internal_times'][0]==10. and d['internal_times'][-1]==10.02
        assert (d['state'][-1,-2:]>source[-2:]).all()
    a,b=[case(out,t['key']) for t in tasks]
    assert np.array_equal(cell_fields(a['state'][0],'local',4),cell_fields(b['state'][0],'well_mixed',4))
    assert not np.array_equal(cell_fields(a['state'][-1],'local',4),cell_fields(b['state'][-1],'well_mixed',4))


@pytest.mark.parametrize('bad',[np.zeros(4),np.full(19,np.nan)])
def test_mapping_rejects_malformed_sources(bad):
    with pytest.raises(ValueError):map_shared(bad,'local',4)


def test_mapping_rejects_unknown_context():
    with pytest.raises(ValueError):map_shared(source_state(4),'unknown',4)
