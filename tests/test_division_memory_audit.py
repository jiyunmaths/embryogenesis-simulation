"""Manufactured algebra and corruption checks for the independent reader."""
import copy
import json
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose,assert_array_equal

from benchmarks.stage_response.division_memory_audit import (
    augmented_rates,bands,bounds,compare,event_map,fd_jacobian,
    perceived_signal,regulator_fluxes,ring_operator,observations,clean,tasks,
)


def fixture():
    cfg=json.loads((Path(__file__).parents[1]/'docs/intrinsic_memory_protocol.json').read_text())
    cfg.update(diffusivity=.0825,division_fractions=[.45,.55])
    cfg['pulse']=dict(start=100.,end=110.,G_gain=.95,N_gain=1.05)
    V=np.array([.45,.55,.45,.55]);targets=np.array([0,3]);x=np.array([
        [.8,1.4,2.,.2],[.7,1.5,2.1,.21],[.9,1.3,2.2,.22],[1.,1.2,2.3,.23]])
    F=np.array([.05,.06,.07,.08]);y=np.r_[x.ravel(),F,np.arange(8.)/10,np.zeros(16),.8,.7]
    return cfg,V,targets,y


def test_face_transport_is_capacity_conservative_and_unequal_mesh_rebuilds():
    cfg,V,targets,y=fixture();L,g=ring_operator(V,cfg['diffusivity'])
    assert_allclose(L.sum(1),0.,atol=1e-15)
    assert_allclose(V@L,0.,atol=1e-15)
    assert_allclose(V[:,None]*L,(V[:,None]*L).T,atol=1e-15)
    assert_array_equal(g,np.full(4,.165))
    post,W,_=event_map(cfg,y,V,targets,'divided');L2,_=ring_operator(W,cfg['diffusivity'])
    assert_allclose(W,[.2025,.2475,.2475,.3025,.2025,.2475,.2475,.3025],atol=1e-16)
    assert_allclose(W@L2,0.,atol=2e-15)
    assert W.sum()==V.sum() and L2.shape==(8,8)


def test_gene_and_ligand_fluxes_balance_without_a_hidden_reservoir():
    cfg,V,targets,y=fixture();n=len(V);m=len(targets)
    for context in ['common','local']:
        S=perceived_signal(cfg,context,'sham',0.,y[4*n:5*n],targets,[0,1])
        f=augmented_rates(cfg,y,S,V,targets)
        assert f.shape==y.shape
        dx=f[:4*n].reshape(n,4)
        assert_allclose(V[targets,None]*dx[targets]-f[7*n:7*n+4*m].reshape(m,4)
                        +f[7*n+4*m:7*n+8*m].reshape(m,4),0.,atol=1e-16)
        assert_allclose(V@f[4*n:5*n]-f[-2]+f[-1],0.,atol=1e-17)
        assert_array_equal(f[5*n:7*n],y[:4*n].reshape(n,4)[:,:2].ravel())
    # S override changes only perceived input, never the physical ligand law.
    common=augmented_rates(cfg,y,np.full(n,.02),V,targets)
    higher=augmented_rates(cfg,y,np.full(n,.09),V,targets)
    assert_array_equal(common[4*n:5*n],higher[4*n:5*n])


def test_division_preserves_each_mother_gnr_and_ligand_and_erases_only_gene_counters():
    cfg,V,targets,y=fixture();y[28:44]=np.arange(16.)
    z,W,selected=event_map(cfg,y,V,targets,'divided');x=y[:16].reshape(4,4);children=z[:32].reshape(4,2,4)
    assert_array_equal(selected,[0,1,6,7])
    assert_allclose((children[:,:,:3]*W.reshape(4,2,1)).sum(1),x[:,:3]*V[:,None],atol=1e-16)
    assert_allclose((z[32:40].reshape(4,2)*W.reshape(4,2)).sum(1),y[16:20]*V,atol=1e-17)
    assert_array_equal(children[:,:,3],np.repeat(x[:,None,3],2,axis=1))
    assert_array_equal(z[40:56],np.repeat(y[20:28].reshape(4,2),2,axis=0).ravel())
    assert_array_equal(z[56:88],np.zeros(32));assert_array_equal(z[-2:],y[-2:])
    u,U,t=event_map(cfg,y,V,targets,'undivided')
    assert_array_equal(u[:28],y[:28]);assert_array_equal(u[28:44],np.zeros(16));assert_array_equal(u[-2:],y[-2:])


def test_adverse_reception_is_local_right_continuous_and_ancestry_only_selects_intervention():
    cfg,V,targets,y=fixture();F=np.tile(y[16:20],(5,1));t=np.array([99.,100.,105.,110.,200.])
    S=perceived_signal(cfg,'local','pulse',t,F,targets,[0,1])
    assert_allclose(S[1:3,targets],F[1:3,targets]*[.95,1.05])
    assert_array_equal(S[[0,3,4]],F[[0,3,4]])
    assert_array_equal(S[:,[1,2]],F[:,[1,2]])
    common=perceived_signal(cfg,'common','pulse',t,F,targets,[0,1])
    assert_allclose(common[1,targets],cfg['common_signal']*np.array([.95,1.05]))
    assert_allclose(common[[0,3,4]],cfg['common_signal'])


def test_intracellular_fd_has_all_four_coordinates_and_signal_input_stays_fixed():
    cfg,V,targets,y=fixture();x=y[:4];S=cfg['common_signal'];B=bounds(cfg['parameters'])
    rates=lambda z:np.subtract(*regulator_fluxes(cfg,z,S))
    J=fd_jacobian(rates,x,B)
    C=np.column_stack([rates(x.astype(complex)+1e-20j*np.eye(4)[i]).imag/1e-20 for i in range(4)])
    assert_allclose(J,C,atol=2e-9,rtol=2e-9)
    assert J.shape==(4,4) and abs(J[3,2])>0


def test_sparse_model_jacobian_matches_independent_full_augmented_complex_step():
    from embryo.division_memory import Equations
    cfg,V,targets,y=fixture();meta=dict(capacities=V,target_indices=targets,target_profiles=np.array([0,1]))
    for context in ['common','local']:
        eq=Equations(cfg,context,meta)
        for arm,clock in [('sham',0.),('pulse',105.)]:
            fun=lambda z:augmented_rates(cfg,z,perceived_signal(cfg,context,arm,clock,z[16:20],targets,[0,1]),V,targets)
            independent=np.column_stack([fun(y.astype(complex)+1e-20j*np.eye(len(y))[i]).imag/1e-20 for i in range(len(y))])
            assert_allclose(eq.rhs(clock,y,arm),fun(y),atol=2e-15,rtol=2e-15)
            assert_allclose(eq.jacobian(clock,y,arm).toarray(),independent,atol=2e-13,rtol=2e-13)


def test_independent_thresholds_and_exact_claims_reject_false_success():
    B=bounds(fixture()[0]['parameters'])
    assert_array_equal(bands(np.array([[.9,.04],[.01,.99],[.4,.7],[.1,.2]])*B[:2],B),[1,0,2,3])
    checks=[]
    compare(lambda n,v,l=0:checks.append((n,v<=l)),'claims',
            dict(count=24,flags=[True,True]),dict(count=0,flags=[False,True]))
    assert not dict(checks)['claims/count'] and not dict(checks)['claims/flags/0']


def test_reconstructs_entire_manufactured_producer_readout_schema():
    from embryo.division_memory import readouts
    cfg=json.loads((Path(__file__).parents[1]/'docs/division_memory_protocol.json').read_text())
    cfg.update(cells=4,populations=2);B=bounds(cfg['parameters']);T=len(cfg['readout_times'])
    initial=dict(capacities=np.array([.45,.55,.45,.55]),targets=np.array([[0,0],[3,3]]),source_dt=np.array([.1,.2]))
    x=np.array([[.9,.04,.7,.3],[.4,.7,.6,.2],[.4,.7,.6,.2],[.01,.95,.7,.3]])*B
    class Cache:
        def __getitem__(self,key):
            ci,pi,context,count,arm,solver=key;div=count=='divided';n=8 if div else 4
            V=np.repeat(initial['capacities'],2)*np.tile(cfg['division_fractions'],4) if div else initial['capacities']
            idx=np.array([0,1,6,7]) if div else np.array([0,3]);profiles=np.repeat([0,1],2) if div else np.array([0,1]);m=len(idx)
            values=np.zeros((151,7*n+8*m+2));values[:,:4*n]=np.repeat(x,2,axis=0).ravel() if div else x.ravel()
            values[:,4*n:5*n]=cfg['common_signal'];gn=np.tile(values[0,:4*n].reshape(n,4)[:,:2],(T,1,1))
            if arm=='pulse':
                gn[1,idx[profiles==0]]+=np.array([-.03,.02])*B[:2]
                gn[1,idx[profiles==1]]+=np.array([.001,-.001])*B[:2]
            origin=V[idx,None]*values[0,:4*n].reshape(n,4)[idx]
            values[-1,7*n:7*n+4*m]=(20*origin).ravel()
            return dict(post_capacities=V,post_target_indices=idx,post_target_profiles=profiles,
                post_state=values,post_origin_amount=origin,window_GN=gn,post_signal=np.full((151,n),cfg['common_signal']),
                root_distance=np.zeros((T,m)),root_qualified=np.ones(m,bool))
    cache=Cache();reported=readouts(cfg,initial,cache)
    shape=(2,2,2,2,2,2,T,2,2)
    data={name:np.full(shape+tail,np.nan) for name,tail in [('GN',(2,)),('raw_GNRE',(4,)),('ligand',()),('signal',()),('root_distance',())]}
    data['production_ratio']=np.full(shape[:6]+(2,2),np.nan);data['root_qualified']=np.zeros(shape[:6]+(2,2),bool)
    marks=np.array([50,60,100,150])
    for task in tasks(cfg):
        ci,pi=task['source_clock'],task['pi'];mi=list(cfg['solvers']).index(task['solver']);hi=cfg['contexts'].index(task['context']);ki=cfg['counts'].index(task['count']);ai=cfg['interventions'].index(task['arm'])
        case=cache[(ci,pi,task['context'],task['count'],task['arm'],task['solver'])];n=len(case['post_capacities']);m=len(case['post_target_indices'])
        for j,target in enumerate(case['post_target_indices']):
            fi=case['post_target_profiles'][j];di=j%2 if ki else 0;slot=(ci,mi,hi,ki,ai,pi,slice(None),fi,di)
            data['GN'][slot]=case['window_GN'][:,target]/B[:2];data['raw_GNRE'][slot]=case['post_state'][marks,4*target:4*target+4]/B
            data['ligand'][slot]=cfg['common_signal'];data['signal'][slot]=cfg['common_signal']
            data['production_ratio'][ci,mi,hi,ki,ai,pi,fi,di]=20.
            if hi==0:
                data['root_distance'][slot]=0.;data['root_qualified'][ci,mi,hi,ki,ai,pi,fi,di]=True
    rebuilt=clean(observations(cfg,initial,data));checks=[]
    compare(lambda n,v,l=0:checks.append((n,v<=l)),'schema',reported,rebuilt,1e-12)
    assert all(ok for _,ok in checks),[n for n,ok in checks if not ok][:20]
    assert np.asarray(rebuilt['common_memory_with_response']).all()
    assert not np.asarray(rebuilt['daughter_retention'])[:,:,:,0,:,:,:,1].any()
    # A pulse path alone cannot rescue failed sham inheritance.
    changed=copy.deepcopy(data)
    changed['GN'][:,:,0,1,0,:,-2:,0,0]=[.82,.05]
    altered=observations(cfg,initial,changed)
    assert altered['paired_inheritance'][:,:,0,1,1].all()
    assert not altered['paired_inheritance'][:,:,0,1,0].any()
    assert not altered['common_memory_with_response'][:,:,1].any()
    # Both sham and pulse need certified endpoint matches under common input.
    changed=copy.deepcopy(data);changed['root_qualified'][:,:,0,1,0]=False
    altered=observations(cfg,initial,changed)
    assert altered['memory_with_response'][:,:,0,1].all()
    assert not altered['common_memory_with_response'][:,:,1].any()
