"""Bounded local formation workflow, local ligand equations and remap checks."""
import copy,json
from pathlib import Path
import numpy as np
import pytest
from numpy.testing import assert_allclose
from embryo.growing_local_formation import Ensemble,Equations,simulate,reference,lift_augmented,daughter_draws
from embryo.growing_local_transport import conservative_flow,ring_geometry
from embryo.growing_profile_formation import simulate as shared_simulate
from benchmarks.stage_response.growing_local_formation import summarize,geometry_receipt,merge
ROOT=Path(__file__).parents[1]
CFG=json.loads((ROOT/'docs/growing_local_formation_protocol.json').read_text())

def small():
    cfg=copy.deepcopy(CFG);cfg.update(cells=4,populations=2,duration=.2,division_time=.05,noise_stop=.1,fine_step=.0025,sample_interval=.01,readout_window=.02,readout_times=[.1,.15,.2])
    cfg['batches']=[dict(ids=[0,1],noise_seed=31,bridge_seed=93,branch_seed=47,branch_bridge_seed=119)]
    initial=dict(x=np.broadcast_to(cfg['initial_cell'],(2,4,4)).copy(),F=np.full((2,4),cfg['initial_ligand']),ids=np.arange(2));initial['initial_total']=initial['F'].sum(-1)
    return cfg,initial

def offroot(initial):
    i={k:v.copy() for k,v in initial.items()};i['x']*=np.array([.7,1.05,.9,.8]);i['x'][...,0]*=np.linspace(.8,1.2,4);i['F']*=np.linspace(.6,1.4,4);i['initial_total']=i['F'].sum(-1);return i

def test_unreduced_local_rates_and_full_analytic_jacobian_match_independent_finite_difference():
    cfg,initial=small();initial=offroot(initial);s=Ensemble(cfg,initial,[0,1]);child=s.fork()
    for population in [s,child]:
        n=len(population.V);eq=Equations(cfg,population.V);y=np.r_[population.x[0].ravel(),population.F[0],np.zeros(2*n+2)];f,J=eq.evaluate(y,True)
        numerical=np.column_stack([(eq.evaluate(y+np.eye(len(y))[i]*1e-6)-eq.evaluate(y-np.eye(len(y))[i]*1e-6))/(2e-6) for i in range(len(y))])
        assert_allclose(J,numerical,atol=3e-9,rtol=1e-7)
        beforex=population.x.copy();beforeF=population.F.copy();dt=1e-5;population.step(dt,np.zeros((2,n,3)),False)
        assert_allclose((population.x[0]-beforex[0]).ravel()/dt,f[:4*n],atol=3e-11,rtol=1e-10)
        assert_allclose((population.F[0]-beforeF[0])/dt,f[4*n:5*n],atol=6e-13,rtol=1e-9)
        assert_allclose(population.V@f[4*n:5*n],f[-2]-f[-1],atol=2e-17,rtol=0)

def test_copied_event_conserves_every_mother_but_local_operator_is_rebuilt():
    cfg,initial=small();initial=offroot(initial);s=Ensemble(cfg,initial,[0,1]);child=s.fork();f=np.asarray(cfg['daughter_fractions'])
    assert np.array_equal(child.x,np.repeat(s.x,2,axis=1));assert np.array_equal(child.F,np.repeat(s.F,2,axis=1))
    assert_allclose((child.x.reshape(2,4,2,4)*f[None,None,:,None]).sum(2),s.x,atol=5e-16,rtol=0)
    assert_allclose((child.F.reshape(2,4,2)*f).sum(2),s.F,atol=2e-17,rtol=0)
    assert child.geometry['K'].shape==(8,8);parentflow=conservative_flow(s.F,s.V,s.geometry['edge_conductances']);childflow=conservative_flow(child.F,child.V,child.geometry['edge_conductances'])
    assert not np.allclose(childflow,np.repeat(parentflow,2,axis=1))
    y=np.r_[s.x[0].ravel(),s.F[0],np.arange(8.),2.,3.];z=lift_augmented(y,f)
    assert np.array_equal(z[-2:],y[-2:]);assert np.array_equal(z[40:56].reshape(8,2),np.repeat(y[20:28].reshape(4,2),2,axis=0))

def test_local_simulation_uses_exact_same_noise_streams_and_event_mapping_as_shared():
    cfg,initial=small();local=simulate(cfg,initial,cfg['batches'][0]);sharedcfg=dict(cfg,context='shared');shared=shared_simulate(sharedcfg,initial,cfg['batches'][0])
    for key in ['coarse_xi','temporal_bridge','branch_xi','branch_temporal_bridge','event_coarse_xi','event_temporal_bridge','event_last_xi','undivided_last_xi','divided_last_xi','last_noise_on']:assert np.array_equal(local[key],shared[key]),key
    assert not np.array_equal(local['prefix_ligand'],shared['prefix_ligand'])
    for key in ['state','F','integral_GN']:assert np.array_equal(local['event_after_'+key],np.repeat(local['event_before_'+key],2,axis=2))
    for arm in ['undivided','divided']:
        assert local[arm+'_max_transport'].max()<1e-14 and local[arm+'_max_budget'].max()<1e-14
        assert np.array_equal(local[arm+'_cell_steps'],shared[arm+'_cell_steps'])

def test_piecewise_adaptive_references_preserve_sampled_and_internal_budget_and_event():
    cfg,initial=small();initial=offroot(initial)
    for arm in ['undivided','divided']:
        rows=[reference(cfg,initial,0,arm,method) for method in ['BDF','Radau']]
        for row in rows:
            assert row['success'];before=np.array(row['event_before']);after=np.array(row['event_after']);assert np.array_equal(after,lift_augmented(before,cfg['daughter_fractions']) if arm=='divided' else before)
            for stage in ['prefix','post']:
                a=np.array(row[stage+'_internal_state']);n=(a.shape[-1]-2)//7;V=np.ones(n) if n==4 else np.tile([.45,.55],4)
                assert abs((a[:,4*n:5*n]*V).sum(-1)-initial['initial_total'][0]-a[:,-2]+a[:,-1]).max()<1e-14
        assert_allclose(rows[0]['prefix_state'],rows[1]['prefix_state'],atol=4e-9,rtol=1e-8);assert_allclose(rows[0]['post_state'],rows[1]['post_state'],atol=4e-9,rtol=1e-8)

def test_summary_reconstructs_2x2_contexts_conditional_flags_and_failed_reference_gates():
    cfg,initial=small();batch=cfg['batches'][0];local=simulate(cfg,initial,batch);shared=shared_simulate(dict(cfg,context='shared'),initial,batch);detinitial=offroot(initial);det=simulate(cfg,detinitial,batch,noise=False)
    refs=[reference(cfg,detinitial,pi,arm,method) for pi in [0,1] for arm in ['undivided','divided'] for method in ['BDF','Radau']]
    for row in refs:row['prefix_times']=np.r_[0.,local['prefix_times']].tolist();row['post_times']=np.r_[cfg['division_time'],local['post_times']].tolist()
    result=summarize(cfg,initial,local,detinitial,det,refs,shared,geometry_receipt(cfg));assert result['numerical_pass'],[c for c in result['checks'] if not c['passed']]
    assert len(result['rows'])==4;assert set(result['contexts'])=={'shared','local'};assert set(result['contrasts'])=={'local_divided_minus_undivided','shared_divided_minus_undivided','difference_of_differences','local_minus_shared_undivided','local_minus_shared_divided'}
    # Context-specific prewindow flags must never be imported from the shared control.
    changed={k:v.copy() for k,v in local.items()};B=np.array([2.202,1.856]);changed['pre_window_GN'][:,:,:2]=B*[.01,.99];changed['pre_window_GN'][:,:,2:]=B*[.99,.01]
    changedresult=summarize(cfg,initial,changed,detinitial,det,refs,shared,geometry_receipt(cfg));assert np.asarray(changedresult['contexts']['local']['readouts']['undivided']['preexisting']).all();assert not np.asarray(changedresult['contexts']['shared']['readouts']['undivided']['preexisting']).any()
    absent=summarize(cfg,initial,local,detinitial,det,[],shared,geometry_receipt(cfg));assert not absent['numerical_pass'];assert any(c['name']=='reference_coverage' and not c['passed'] for c in absent['checks'])

def test_cfl_failure_stops_without_timestep_rescue():
    cfg,initial=small();cfg['diffusivity']=1e5
    with pytest.raises(ValueError,match='CFL'):simulate(cfg,initial,cfg['batches'][0])
