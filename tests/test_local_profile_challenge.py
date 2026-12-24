"""Local cue locality, sparse derivatives, exact pulse schedules and readouts."""
import copy,json
from pathlib import Path
import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.sparse import issparse
from embryo.local_profile_challenge import Equations,extract_initial,reception,solve_case,readouts,response_rows,validate
from benchmarks.stage_response.local_profile_challenge import summarize,plan,CaseStore
ROOT=Path(__file__).parents[1]
CFG=json.loads((ROOT/'docs/local_profile_challenge_protocol.json').read_text())

def small():
    c=copy.deepcopy(CFG);c.update(cells=4,mothers=2,populations=2,capacities=[.45,.55,.45,.55],pulse_end=.05,duration=.2,readout_times=[.05,.1,.2],readout_window=.02,sample_interval=.01,maximum_integrations=40,maximum_segments=80)
    x=np.zeros((2,2,4,4));x[:]=np.array([[1.9,.02,3.,.6],[1.9,.03,2.8,.5],[.02,1.7,1.,.05],[.03,1.65,1.1,.04]]);x[1,...,0]*=1.001
    F=np.broadcast_to(np.array([.03,.08,.04,.1]),(2,2,4)).copy();F[1]*=1.001;V=np.array(c['capacities']);origin=np.full(2,.1);P=np.full((2,2),.3);D=origin+P-(F*V).sum(-1)
    initial=dict(x=x,F=F,production=P,degradation=D,donor_GN=x[...,:2].copy(),initial_total=origin,ids=np.arange(2),capacities=V,source_dt=np.array([.000625,.00125]),source_codes=np.broadcast_to([1,1,0,0],(2,2,4)).copy(),targets=np.array([[0,0],[2,2]]))
    return c,initial

def test_sparse_full_analytic_jacobian_matches_finite_difference_and_rhs_skips_jacobian():
    c,i=small();eq=Equations(c);n=c['cells'];y=np.r_[i['x'][0,0].ravel(),i['F'][0,0],np.zeros(2*n),.3,i['degradation'][0,0]]
    for arm in c['arms']:
        target=-1 if arm=='sham' else 0 if arm.startswith('low') else 2;g,o=reception(c,arm,0.,target);J=eq.jacobian(y,g,o);assert issparse(J)
        numerical=np.column_stack([(eq.rhs(y+np.eye(len(y))[j]*1e-6,g,o)-eq.rhs(y-np.eye(len(y))[j]*1e-6,g,o))/(2e-6) for j in range(len(y))]);assert_allclose(J.toarray(),numerical,atol=3e-9,rtol=2e-7)
    eq.jacobian=lambda *a:(_ for _ in ()).throw(RuntimeError('Jacobian called'))
    assert np.isfinite(eq.rhs(y,*reception(c,'low_hold',0.,0))).all()

def test_local_instruction_changes_only_target_ERK_direct_rhs_and_never_ligand_mass():
    c,i=small();eq=Equations(c);n=c['cells'];y=np.r_[i['x'][0,0].ravel(),i['F'][0,0],np.zeros(2*n),.3,i['degradation'][0,0]];sham=eq.rhs(y,*reception(c,'sham',0.,-1))
    for arm,target in [('low_withdraw',0),('high_hold',2)]:
        signal=reception(c,arm,0.,target);d=eq.rhs(y,*signal)-sham;allowed=np.zeros(len(y),bool);allowed[4*target+3]=True;assert not d[~allowed].any();assert d[allowed].any()
        rhs=eq.rhs(y,*signal);assert_allclose(rhs[4*n:5*n]@i['capacities'],rhs[-2]-rhs[-1],atol=3e-17,rtol=0)
    g,o=reception(c,'low_withdraw',c['pulse_end'],0);assert np.array_equal(g,np.ones(n)) and not o.any()
    g,o=reception(c,'low_hold',c['pulse_end'],0);assert g[0]==.25

def test_common_source_tags_choose_lowest_targets_without_averaging_raw_states():
    c,i=small();parent=dict(ids=i['ids'],dt=i['source_dt'],capacities_divided=i['capacities'])
    for name,value in [('state',i['x']),('ligand',i['F']),('production',i['production']),('degradation',i['degradation']),('window_GN',i['donor_GN'])]:parent['divided_'+name]=np.repeat(value[:,None],2,axis=1)
    extracted=extract_initial(c,parent,dict(initial_total=i['initial_total']));assert np.array_equal(extracted['x'],i['x']);assert not np.array_equal(extracted['x'][0],extracted['x'][1]);assert np.array_equal(extracted['targets'],[[0,0],[2,2]])
    parent['divided_window_GN'][1,-1,0,0]=[.4*2.202,.4*1.856];parent['divided_window_GN'][:,-1,1,:]=[.4*2.202,.4*1.856]
    extracted=extract_initial(c,parent,dict(initial_total=i['initial_total']));assert extracted['targets'][0,0]==1 and(extracted['targets'][:,1]==-1).all()

def test_adaptive_solvers_have_exact_common_pulse_prefix_and_conservative_budget():
    c,i=small()
    for solver in c['solvers']:
        a,_=solve_case(c,i,0,0,'low_withdraw',solver);b,_=solve_case(c,i,0,0,'low_hold',solver);mask=a['times']<=c['pulse_end'];assert np.array_equal(a['state'][mask],b['state'][mask]);am=a['internal_times']<=c['pulse_end'];bm=b['internal_times']<=c['pulse_end'];assert np.array_equal(a['internal_times'][am],b['internal_times'][bm]);assert np.array_equal(a['internal_state'][am],b['internal_state'][bm]);assert np.array_equal(a['boundary_before'],a['boundary_after'])
        for values in [a['state'],a['internal_state']]:assert abs(values[:,16:20]@i['capacities']-i['initial_total'][0]-values[:,-2]+values[:,-1]).max()<1e-14
        bi=round(c['pulse_end']/c['sample_interval']);assert_allclose(a['signal'][bi],a['state'][bi,16:20],atol=0,rtol=0);assert b['signal'][bi,0]==.25*b['state'][bi,16]

def test_whole_manufactured_matrix_qualifies_and_case_store_reads_bounded_fields(tmp_path):
    c,i=small();cache={};(tmp_path/'cases').mkdir()
    for task in plan(c):
        key=(task['source_clock'],task['pi'],task['arm'],task['solver']);case,_=solve_case(c,i,*key);cache[key]=case;np.savez_compressed(tmp_path/'cases'/(task['key']+'.npz'),**case)
    result=summarize(c,i,cache);assert result['numerical_pass'],[x for x in result['numerical_checks'] if not x['passed']];assert result['trajectory_count']==40 and result['solver_segments']==80
    store=CaseStore(tmp_path);assert set(store.readout_case((0,0,'sham','BDF')))=={'window_GN','state','signal'};assert store[(0,0,'sham','BDF')]['state'].shape==(21,30)
    assert readouts(c,i,store)==result['readouts']

def test_robust_recovery_intersects_source_clocks_and_excludes_unstable_shams():
    c,i=small();B=np.array([2.202,1.856]);cache={};n=4;times=np.array([0.,.05,.1,.2]);c.update(sample_interval=.05,readout_times=[.05,.1,.2],duration=.2)
    for ci in range(2):
        for mi,solver in enumerate(c['solvers']):
            for arm in c['arms']:
                for pi in range(2):
                    GN=np.broadcast_to(np.array([[.9,.01],[.9,.01],[.01,.9],[.01,.9]]),(3,4,2)).copy()
                    if arm.startswith('low'):
                        GN[0,0]=[.01,.9]
                        if arm.endswith('hold'):GN[:,0]=[.01,.9]
                        elif ci==1 and pi==1:GN[1:,0]=[.4,.4]
                    if arm.startswith('high'):
                        GN[0,2]=[.9,.01]
                        if arm.endswith('hold'):GN[:,2]=[.9,.01]
                    if arm=='sham' and ci==1 and pi==0:GN[1,2]=[.4,.4]
                    state=np.zeros((5,30));state[[1,2,4],:16]=np.concatenate([GN*B,np.ones((3,4,2))],-1).reshape(3,16);cache[(ci,pi,arm,solver)]=dict(window_GN=GN*B,state=state,signal=np.zeros((5,4)))
    out=readouts(c,i,cache);assert np.asarray(out['effective']).all();assert out['recovered'][0][0][0][1];assert not out['robust']['recovered_both'][0][0][1];assert out['source_sensitive'][0][0][1]
    assert not out['sham_stable'][1][0][1][0] and not out['recovered'][1][0][1][0];assert out['held_sustained'][0][0][0][0];assert out['coexpressed'][1][0][0][1]
    rows,robust=response_rows(c,out);assert len(rows)==8 and len(robust)==4;assert robust[0]['all_preparations']==2


def test_no_target_remains_in_cohort_and_runs_exactly_as_sham():
    c,i=small();i['targets'][0,0]=-1
    for solver in c['solvers']:
        a,_=solve_case(c,i,0,0,'low_withdraw',solver);b,_=solve_case(c,i,0,0,'sham',solver);assert np.array_equal(a['state'],b['state']);assert int(a['target'])==-1
    c['pulse_end']=.051
    with pytest.raises(ValueError):validate(c)
