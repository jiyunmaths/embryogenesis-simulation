"""Conservative source/fork, finite-pool, Jacobian and hidden-error fixtures."""
import copy,json
from pathlib import Path
import numpy as np
import pytest
from numpy.testing import assert_allclose
from embryo.profile_partition import Equations,extract_initial,family_average,prepare,solve_case
from embryo.noise_formation import cell_terms,ligand_production
from benchmarks.stage_response.profile_partition import key,method_outcome_disagreements,outcome,summarize

CFG=json.loads((Path(__file__).parents[1]/'docs/profile_partition_protocol.json').read_text())

def small():
    cfg=copy.deepcopy(CFG);cfg.update(cells=4,populations=2,duration=.2,sample_interval=.02,readout_times=[.1,.2],readout_window=.04)
    cfg['solvers']['max_step']=.005
    x=np.array([[[.4+.04*i,.8-.03*i,2.2+.02*i,.25+.01*i] for i in range(4)] for p in range(2)])
    x[1,:,:3]*=[1.1,.9,.95];F=np.stack([np.full(4,.06),np.full(4,.065)]);Q=F.sum(-1);origin=np.full(2,4*cfg['initial_ligand']);P=np.array([.4,.6]);D=origin+P-Q
    initial=dict(x=x,F=F,Q=Q,production=P,degradation=D,initial_total=origin,donor_GN=x[...,:2].copy(),ids=np.arange(2))
    return cfg,initial

@pytest.mark.parametrize('arm',['undivided','copied','partitioned'])
def test_each_mother_amount_capacity_ligand_budget_and_E_mapping(arm):
    cfg,initial=small();p=prepare(cfg,initial,0,arm);n=len(p['capacities']);c=p['capacities'];f=p['family'];x=p['state'][:4*n].reshape(n,4)
    assert c.sum()==4 and p['state'][4*n]==initial['Q'][0]
    assert np.array_equal(p['state'][-2:],[initial['production'][0],initial['degradation'][0]])
    assert (p['state'][4*n+1:6*n+1]==0).all()
    for i in range(4):
        assert c[f==i].sum()==1.
        assert_allclose((x[f==i,:3]*c[f==i,None]).sum(0),initial['x'][0,i,:3],rtol=0,atol=5e-16)
        assert np.array_equal(x[f==i,3],np.full((f==i).sum(),initial['x'][0,i,3]))
    if arm!='undivided':assert np.array_equal(c,np.tile([.45,.55],4))
    if arm=='copied':assert np.array_equal(x,np.repeat(initial['x'][0],2,0))
    if arm=='partitioned':
        assert_allclose(x[::2,:3],initial['x'][0,:,:3]*(.5/.45),atol=0,rtol=0)
        assert_allclose(x[1::2,:3],initial['x'][0,:,:3]*(.5/.55),atol=0,rtol=0)


def test_exact_copied_rhs_and_full_jacobian_commute_with_linear_lift():
    cfg,initial=small();a=prepare(cfg,initial,0,'undivided');b=prepare(cfg,initial,0,'copied');N=4
    def lift(y):return np.r_[np.repeat(y[:4*N].reshape(N,4),2,axis=0).ravel(),y[4*N],np.repeat(y[4*N+1:6*N+1].reshape(N,2),2,axis=0).ravel(),y[-2:]]
    ea,eb=Equations(cfg,a['capacities']),Equations(cfg,b['capacities']);fa,Ja=ea.evaluate(a['state']);fb,Jb=eb.evaluate(b['state'])
    assert_allclose(fb,lift(fa),atol=3e-15,rtol=3e-15)
    v=np.linspace(-.1,.2,len(a['state']));assert_allclose(Jb@lift(v),lift(Ja@v),atol=3e-14,rtol=3e-14)
    assert b['state'][32]/b['capacities'].sum()==initial['Q'][0]/4
    assert_allclose(fb[-2:],fa[-2:],atol=1e-17)

@pytest.mark.parametrize('arm',['undivided','copied','partitioned'])
def test_analytic_jacobian_matches_complex_step_and_vector_rhs_matches_cell_circuit(arm):
    cfg,initial=small();p=prepare(cfg,initial,0,arm);eq=Equations(cfg,p['capacities']);y=p['state'];f,J=eq.evaluate(y)
    numerical=np.column_stack([eq.evaluate(y.astype(complex)+1e-20j*np.eye(len(y))[j],False)[0].imag/1e-20 for j in range(len(y))])
    assert_allclose(J,numerical,rtol=3e-12,atol=3e-12)
    n=eq.n;x=y[:4*n].reshape(n,4);F=y[4*n]/eq.total
    for i in range(n):assert_allclose(f[4*i:4*i+4],eq.cell.rhs(x[i],F),atol=3e-15,rtol=3e-14)
    assert_allclose(f[4*n],f[-2]-f[-1],atol=0)


def test_no_upper_clipping_after_equal_amount_unequal_capacity_partition():
    cfg,initial=small();initial['x'][0,:,1]=1.84
    d,_=solve_case(cfg,initial,0,'partitioned','BDF');n=8
    assert d['state'][0,1]>1.856
    assert d['state'][0,1]==1.84*(.5/.45)
    assert d['state'][0,4*n]==initial['Q'][0]
    assert d['internal_state'][0,1]==d['state'][0,1]


@pytest.fixture
def short_cases():
    cfg,initial=small();cache={};records=[]
    for pi in range(2):
        for arm in cfg['arms']:
            for method in cfg['methods']:
                d,r=solve_case(cfg,initial,pi,arm,method);cache[key(pi,arm,method)]=d;records.append(r)
    return cfg,initial,cache,records


def test_short_complete_summary_preserves_original_budget_origin_and_qualifies(short_cases):
    cfg,initial,cache,records=short_cases;r=summarize(cfg,initial,cache,records)
    assert r['numerical_pass'],[c for c in r['checks'] if not c['passed']]
    assert r['integrations']==12 and r['new_developmental_histories']==0
    for case_key,d in cache.items():
        pi=int(case_key.split('-')[0]);n=len(d['capacities']);Q=d['state'][:,4*n];P,D=d['state'][:,-2:].T
        assert abs(Q-initial['initial_total'][pi]-P+D).max()<1e-12
        assert np.array_equal(d['state'][0,-2:],[initial['production'][pi],initial['degradation'][pi]])
    assert not np.array_equal(initial['Q'],initial['initial_total'])


def test_copy_gate_detects_opposite_daughter_errors_hidden_by_family_mean(short_cases):
    cfg,initial,cache,records=short_cases;damaged=copy.deepcopy(cache);d=damaged[key(0,'copied','BDF')]
    d['window_GN'][0,0,0]+=.001;d['window_GN'][0,1,0]-=.001*.45/.55
    r=summarize(cfg,initial,damaged,records);g={c['name']:c for c in r['checks']}
    assert not g['0-copied-BDF/copy_windows']['passed']
    assert g['0-copied-BDF/copy_family_windows']['passed']


def test_per_mother_gate_detects_exchange_hidden_by_global_conservation(short_cases):
    cfg,initial,cache,records=short_cases;damaged=copy.deepcopy(cache);d=damaged[key(0,'partitioned','BDF')]
    x=d['state'][0,:32].reshape(8,4);x[:2,0]+=.01;x[2:4,0]-=.01
    r=summarize(cfg,initial,damaged,records);g={c['name']:c for c in r['checks']}
    assert g['0-partitioned-BDF/GNR_amount_partition']['passed']
    assert not g['0-partitioned-BDF/GNR_amount_partition_each_mother']['passed']


def test_method_gate_includes_individual_children_and_band_only_counts():
    a=dict(retained_cell=[True,False],family_retained_counts=[1],family_band_counts=[2],retained_opposing=True)
    b=dict(retained_cell=[False,True],family_retained_counts=[1],family_band_counts=[2],retained_opposing=True)
    assert method_outcome_disagreements(a,b)==2
    b['retained_cell']=a['retained_cell'];b['family_band_counts']=[1];b['retained_opposing']=False
    assert method_outcome_disagreements(a,b)==2


def test_daughter_counts_cannot_promote_one_G_mother_to_two_G_families():
    cfg,initial=small();d,_=solve_case(cfg,initial,0,'copied','BDF');u,_=solve_case(cfg,initial,0,'undivided','BDF')
    donor=np.array([[.01*2.202,.99*1.856]]*2+[[.9*2.202,.01*1.856],[.5*2.202,.6*1.856]])
    initial['donor_GN'][0]=donor;d['window_GN'][:]=np.repeat(donor,2,0);u['window_GN'][:]=donor
    r=outcome(cfg,initial,0,'copied','BDF',d,u)
    assert not r['source_opposing'] and not r['retained_opposing']
    assert np.asarray(r['all_G']).sum(-1).tolist()==[1,1]
    assert np.asarray(r['family_band_counts']).tolist()==[2]*4
    assert len(r['retained_cell'])==8 and len(r['family_retained'])==4


def test_source_extraction_keeps_raw_t200_separate_window_and_original_amount_origin():
    cfg,initial=small();cfg['source'].update(sample_index=1,readout_index=1)
    shape=(2,2,3,3,3,2,4);x=np.arange(np.prod(shape)*4,dtype=float).reshape(shape+(4,));F=np.arange(np.prod(shape),dtype=float).reshape(shape)/100+1
    counters=np.arange(np.prod(shape[:-1]),dtype=float).reshape(shape[:-1]);window=x[...,:2]+7
    parent=dict(state=x,ligand=F,production=counters,degradation=counters+3,window_GN=window,ids=np.arange(2));pinit=dict(F=np.full((3,2,4),.06))
    got=extract_initial(cfg,parent,pinit);ix=(0,1,0,2,0)
    assert np.array_equal(got['x'],x[ix]) and np.array_equal(got['donor_GN'],window[ix])
    assert np.array_equal(got['Q'],F[ix].sum(-1))
    assert np.array_equal(got['initial_total'],pinit['F'][0].sum(-1))
    assert not np.array_equal(got['initial_total'],got['Q'])
