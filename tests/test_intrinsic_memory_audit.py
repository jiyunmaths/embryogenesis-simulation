"""Manufactured checks for the independent isolated-memory saved-data reader."""
import json
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose,assert_array_equal

from benchmarks.stage_response.intrinsic_memory_audit import (
    augmented_rates,bands,bounds,case_initial,compare,eig_error,
    fd_jacobian,final_rates,physical_rates,received_signal,
    reconstruct_initial,regulator_fluxes,task_list,observations,rows,
)

CFG=json.loads((Path(__file__).parents[1]/'docs/intrinsic_memory_protocol.json').read_text())


def test_layout_flux_budgets_and_reception_are_independent():
    y=np.zeros(17);y[:5]=[.8,1.4,2.,.2,.07];V=.45
    S=received_signal(CFG,'common','native',0.,y[4])
    f=augmented_rates(CFG,y,S,'common',V)
    assert f.shape==(17,)
    assert_allclose(V*f[:4]-f[7:11]+f[11:15],0.,atol=1e-16)
    assert_allclose(V*f[4]-f[15]+f[16],0.,atol=1e-16)
    assert_array_equal(f[5:7],y[:2])
    assert_allclose(f[:5],physical_rates(CFG,y[:5],S,'common'))
    # Common reception ignores self-ligand without suppressing its physical flux.
    changed=y.copy();changed[4]=.01
    g=augmented_rates(CFG,changed,S,'common',V)
    assert_array_equal(g[:4],f[:4]);assert g[4]!=f[4]


def test_right_continuous_pulse_and_support_hierarchy():
    t=np.array([0.,99.,100.,109.,110.,200.]);F=np.arange(6.)/100
    S=CFG['common_signal']
    assert_allclose(received_signal(CFG,'common','pulse',t,F),[S,S,S*1.1,S*1.1,S,S])
    assert_array_equal(received_signal(CFG,'autocrine','native',t,F),F)
    assert_array_equal(received_signal(CFG,'blocked','native',t,F),np.zeros(6))
    assert_allclose(received_signal(CFG,'no_auto','pulse',t,F),[S,S,S*1.1,S*1.1,S,S])


def test_ablation_deletes_only_direct_production_terms():
    x=np.array([.8,1.4,2.,.2]);S=.06;p=CFG['parameters']
    prod,loss=regulator_fluxes(CFG,x,S,'common');ablated,loss2=regulator_fluxes(CFG,x,S,'no_auto')
    expected=np.array([p['vsg2']*x[0]**p['s']/(p['Kag2']**p['s']+x[0]**p['s'])/(1+(x[1]/p['Kig'])**p['q']),
        p['vsn2']*x[1]**p['v']/(p['Kan']**p['v']+x[1]**p['v'])/(1+(x[0]/p['Kin2'])**p['w']),0.,0.])
    assert_allclose(prod-ablated,expected,atol=1e-15);assert_array_equal(loss,loss2)


def test_full5d_fd_includes_own_ligand_feedback_only_in_autocrine():
    y=np.array([.8,1.4,2.,.2,.06]);scale=np.r_[bounds(CFG['parameters']),CFG['common_signal']]
    Jcommon=fd_jacobian(lambda z:final_rates(CFG,z,'common'),y,scale)
    Jauto=fd_jacobian(lambda z:final_rates(CFG,z,'autocrine'),y,scale)
    assert_array_equal(Jcommon[:4,4],np.zeros(4))
    assert Jauto[3,4]>0 and Jauto[4,1]>0
    assert_allclose(Jcommon[4,4],-CFG['ligand_parameters']['kdf'],atol=1e-11)
    assert eig_error([-1.,-2.],[-2.,-1.])==0
    assert eig_error([-1.,-2.],[-2.,1.])>=1


def test_source_selected_cells_keep_their_own_clocks_and_wash_budget():
    x=np.arange(2*24*32*4,dtype=float).reshape(2,24,32,4)/10000
    F=np.arange(2*24*32,dtype=float).reshape(2,24,32)/10000
    source=dict(x=x,F=F,targets=np.tile([[1],[3]],(1,24)),donor_GN=x[...,:2],
        source_codes=np.zeros((2,24,32),int),capacities=np.tile([.45,.55],16),source_dt=np.array([.000625,.00125]),ids=np.arange(24))
    initial=reconstruct_initial(CFG,source,CFG['uniform_state'])
    assert_array_equal(initial['x'][:,0,0],x[:,0,1]);assert_array_equal(initial['x'][:,0,1],x[:,0,3])
    assert_allclose(initial['wash_amount'],initial['capacities'][None]*(CFG['common_signal']-initial['source_F']))
    task=task_list(CFG)[0];native=case_initial(CFG,initial,task)
    assert native.shape==(17,) and (native[5:]==0).all() and native[4]==CFG['common_signal']
    assert_array_equal(native[:4],x[0,0,1])
    mixed=case_initial(CFG,initial,{**task,'variant':'mix10'})
    assert_allclose(mixed[:4],.9*x[0,0,1]+.1*np.array(CFG['uniform_state']))
    reset=case_initial(CFG,initial,{**task,'variant':'RE_reset'})
    assert_array_equal(reset[:2],native[:2]);assert_array_equal(reset[2:4],CFG['uniform_state'][2:])


def test_complete_matrix_no_cell_solver_clock_replication_inflation():
    tasks=task_list(CFG)
    assert len(tasks)==2304 and len({t['key'] for t in tasks})==2304
    assert len({t['pi'] for t in tasks})==24
    assert 3*len(tasks)==CFG['maximum_segments']


def test_classification_and_count_reader_rejects_false_positive():
    B=bounds(CFG['parameters'])
    assert_array_equal(bands(np.array([[0.,.99],[.9,0.],[.4,.7],[.79,.12]])*B[:2],B),[0,1,2,3])
    checks=[]
    check=lambda name,value,limit=0:checks.append((name,value<=limit))
    compare(check,'memory_count',{'count':24,'flags':[True,False]}, {'count':0,'flags':[False,False]})
    assert any(not ok for name,ok in checks)
    assert not dict(checks)['memory_count/count']


def test_full_regulator_memory_is_separate_from_GN_only_memory_and_merging():
    # Manufactured observations only: no new trajectory or equilibrium solve.
    cv=[dict(context=c,variant=v) for c in CFG['contexts'] for v in CFG['variants'][c]]
    shape=(2,2,12,24,2);GN=np.empty(shape+(4,2));GN[...,0,:,:]=[.9,.04];GN[...,1,:,:]=[.01,.95]
    x=np.empty(shape+(4,5));x[...,:2]=GN;x[...,2:]=[.7,.3,.5]
    B=bounds(CFG['parameters']);scales=np.r_[B,CFG['common_signal']]
    r=x[...,-1,:].copy();source=np.empty((2,24,2,4));source[:,:,0]=[.9,.04,.7,.3];source[:,:,1]=[.01,.95,.7,.3]
    reset=cv.index(dict(context='common',variant='RE_reset'))
    x[:,:,reset,:,:,:,:]=[.4,.7,.6,.2,.5];r[:,:,reset]=[.4,.7,.6,.2,.5]
    pulse=cv.index(dict(context='common',variant='pulse'))
    GN[:,:,pulse,:,0,1,0]+=.02
    data=dict(context_variants=cv,GN=GN,normalized_state=x,signal=np.zeros(shape+(4,)),
        normalized_root=r,root_state=r*scales,root_qualified=np.ones(shape,bool),settled=np.ones(shape,bool),
        production_turnover=np.full(shape,20.),root_max_real=np.full(shape,-.1),root_distance=np.zeros(shape),
        source_distance=np.zeros(shape+(4,)))
    out=observations(CFG,dict(source_dt=np.array([.1,.2]),x=source*B),data)
    assert out['conditional_memory'].all()
    assert not out['GN_encoded_memory'].any()
    assert out['conditional_memory_with_response'].all()
    assert not out['pair_merged'][:,:,0].any()
    assert out['robust']['conditional_memory'].shape==(2,24)
    by_clock,robust=rows(CFG,out)
    assert by_clock[0]['memory_count']==24 and by_clock[0]['GN_encoded_memory_count']==0
    assert robust[0]['memory_both_count']==24
    # Invalidly changing one count is rejected even if every trajectory is kept.
    altered=json.loads(json.dumps(robust));altered[0]['memory_both_count']=0;checks=[]
    compare(lambda n,v,l=0:checks.append(v<=l),'reported/robust_rows',altered,robust)
    assert not all(checks)


def test_reader_reconstructs_known_producer_fields_on_manufactured_data():
    # Algebraic rate comparison is allowed preflight; no scientific trajectories.
    from embryo.intrinsic_memory import Equations
    y=np.zeros(17);y[:5]=[.8,1.4,2.,.2,.07]
    for context in CFG['contexts']:
        eq=Equations(CFG,context,.55)
        S=received_signal(CFG,context,'native',0.,y[4])
        assert_allclose(augmented_rates(CFG,y,S,context,.55),eq.rhs(y,S),atol=2e-15)
        scales=np.r_[bounds(CFG['parameters']),CFG['common_signal']]
        J=fd_jacobian(lambda v:final_rates(CFG,v,context),y[:5],scales)
        assert_allclose(J,eq.physical_jacobian(y[:5]),atol=1e-8)


def test_entire_independent_summary_schema_matches_on_manufactured_cases():
    from embryo.intrinsic_memory import readouts
    from benchmarks.stage_response.intrinsic_memory import summary_rows
    from benchmarks.stage_response.intrinsic_memory_audit import clean
    cv=[dict(context=c,variant=v) for c in CFG['contexts'] for v in CFG['variants'][c]]
    shape=(2,2,12,24,2);B=bounds(CFG['parameters']);scales=np.r_[B,CFG['common_signal']]
    initial=dict(x=np.zeros((2,24,2,4)),capacities=np.full((24,2),.5),source_dt=np.array([.1,.2]))
    initial['x'][:,:,0]=np.array([.9,.04,.7,.3])*B
    initial['x'][:,:,1]=np.array([.01,.95,.7,.3])*B
    class Cache:
        def __getitem__(self,key):
            ci,pi,profile,context,variant,solver=key;ip=CFG['profiles'].index(profile)
            y=np.zeros((201,17));y[:,:4]=initial['x'][ci,pi,ip];y[:,4]=CFG['common_signal']
            if variant=='RE_reset':y[:,:4]=[.4*B[0],.7*B[1],.6*B[2],.2]
            gn=np.tile(y[-1,:2],(4,1))
            if variant=='pulse' and ip==0:gn[1,0]+=.02*B[0]
            y[-1,7+ip]=20*.5*y[0,ip]
            return dict(state=y,window_GN=gn,signal=np.full(201,CFG['common_signal']),root_state=y[-1,:5],
                root_qualified=np.array(True),settled=np.array(True),root_max_real=np.array(-.1),root_distance=np.array(0.))
    cache=Cache();reported=readouts(CFG,initial,cache)
    collected=dict(context_variants=cv,GN=np.empty(shape+(4,2)),normalized_state=np.empty(shape+(4,5)),
        signal=np.empty(shape+(4,)),root_state=np.empty(shape+(5,)),normalized_root=np.empty(shape+(5,)),
        root_qualified=np.ones(shape,bool),settled=np.ones(shape,bool),production_turnover=np.full(shape,20.),
        root_max_real=np.full(shape,-.1),root_distance=np.zeros(shape),source_distance=np.zeros(shape+(4,)))
    for task in task_list(CFG):
        ci,pi=task['source_clock'],task['pi'];ip=CFG['profiles'].index(task['profile']);mi=list(CFG['solvers']).index(task['solver'])
        vi=cv.index(dict(context=task['context'],variant=task['variant']));index=(ci,mi,vi,pi,ip)
        case=cache[(ci,pi,task['profile'],task['context'],task['variant'],task['solver'])]
        collected['GN'][index]=case['window_GN']/B[:2]
        collected['normalized_state'][index]=case['state'][[100,110,150,200],:5]/scales
        collected['signal'][index]=case['signal'][[100,110,150,200]]
        collected['root_state'][index]=case['root_state'];collected['normalized_root'][index]=case['root_state']/scales
        collected['source_distance'][index]=abs((case['state'][[100,110,150,200],:4]-initial['x'][ci,pi,ip])/B).max(-1)
    rebuilt=clean(observations(CFG,initial,collected));checks=[]
    compare(lambda name,value,limit=0:checks.append((name,value<=limit)), 'schema',reported,rebuilt,1e-12)
    assert all(ok for name,ok in checks),[name for name,ok in checks if not ok][:20]
    expected_rows=summary_rows(CFG,reported)
    assert rows(CFG,rebuilt)==expected_rows
