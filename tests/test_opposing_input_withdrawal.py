"""Common-state forks, input restoration and operational recovery criteria."""
import copy
import numpy as np
import pytest
from embryo.graph_cleavage import model
from embryo.network_formation import case, read
from embryo.opposing_input_control import OccupancyControl
from embryo.opposing_input_withdrawal import PROTOCOL, classify, plan, prepare, solve_job
from test_graph_daughter_exchange import source
from test_network_formation import complex_jacobian


def parent(cfg,challenged=True):
    s=source(cfg);s['times']=np.array([280.]);n=cfg['cells'];s['targets']=np.array([1,2]);s['forced_sites']=np.array([1,2]) if challenged else np.array([],dtype=int)
    s['forced_u']=np.array([0.,.0634541502666576]) if challenged else np.array([],dtype=float)
    F=s['state'][:,4*n:5*n]/s['capacities'];u=F/(cfg['parameters']['Kd']+F);u[:,s['forced_sites']]=s['forced_u'];s['input_occupancy']=u
    return s


def test_fixed_budget_variant_mapping_and_time_windows():
    cfg=read(PROTOCOL);tasks=plan(cfg)
    assert len(tasks)==32 and len({t['key'] for t in tasks})==32
    assert cfg['start_time']==280. and cfg['duration']==370. and cfg['late_window']==20. and cfg['samples']==361
    assert cfg['variants']['BDF_corrected']==dict(method='BDF',rtol=1e-10,atol=1e-15)
    for t in tasks:
        if t['variant']=='BDF_corrected':assert t['parent'].endswith('BDF_original')
        assert t['parent'].startswith('bounded_opposing' if t['arm'] in ('maintained','withdrawn') else 'native')


def test_common_state_fork_copies_original_inputs_without_reselection():
    cfg=read(PROTOCOL);cfg.update(cells=8,parent_families=4);s=parent(cfg);original=copy.deepcopy(s)
    held,withdrawn=prepare(s,'maintained'),prepare(s,'withdrawn')
    for k in ['state','capacities','conductances','family','targets','source_forced_sites','source_forced_u']:assert np.array_equal(held[k],withdrawn[k])
    assert np.array_equal(held['state'],s['state'][-1]) and np.array_equal(held['forced_u'],s['forced_u'])
    assert len(withdrawn['forced_sites'])==len(withdrawn['forced_u'])==0
    # Opposite source G ordering must not change the inherited intervention.
    s['state'][-1,4],s['state'][-1,8]=s['state'][-1,8],s['state'][-1,4]
    assert np.array_equal(prepare(s,'maintained')['forced_u'],held['forced_u'])
    assert np.array_equal(original['input_occupancy'],s['input_occupancy'])


def test_withdrawal_restores_complete_natural_rhs_jacobian_and_preserves_amount_law():
    cfg=read(PROTOCOL);cfg.update(cells=8,parent_families=4);s=parent(cfg);w=prepare(s,'withdrawn');h=prepare(s,'maintained');m=model(cfg,w);y=w['state']
    fw=OccupancyControl(m,w['conductances'],w['forced_sites'],w['forced_u']);fh=OccupancyControl(m,h['conductances'],h['forced_sites'],h['forced_u'])
    assert np.array_equal(fw.rhs(280.,y),m.augmented_rhs(280.,y,w['conductances']))
    assert np.array_equal(fw.jacobian(280.,y),m.augmented_jacobian(280.,y,w['conductances']))
    assert np.allclose(fw.jacobian(280.,y),complex_jacobian(lambda z:fw.rhs(280.,z),y),rtol=3e-12,atol=3e-12)
    d=fw.rhs(280.,y)-fh.rhs(280.,y);mask=np.ones(len(d),bool);mask[4*w['targets']+3]=False
    assert np.array_equal(d[mask],np.zeros(mask.sum())) and np.all(d[4*w['targets']+3]!=0)


@pytest.mark.parametrize('state,label',[('original','returned_toward_original'),('opposite','retained_reversed_profile'),('midpoint','mixed_or_unresolved')])
def test_late_classification_is_mutually_exclusive_and_requires_both_markers_and_profile(state,label):
    a=np.tile([.8,.2,.7,.6],(3,1));b=np.tile([.2,.8,.2,.1],(3,1));x=a if state=='original' else b if state=='opposite' else (a+b)/2
    result=classify(x,a,b,np.ones(4),np.array([False,True,True]),.01,.01)
    assert result['classification']==label
    assert not(result['retention']['qualified_switch'] and result['return_to_original']['qualified_switch'])
    if state=='opposite':
        x=x.copy();x[-1]=a[-1]
        assert classify(x,a,b,np.ones(4),np.array([False,True,True]),.01,.01)['classification']=='mixed_or_unresolved'


def test_short_branch_runs_keep_full_initial_state_and_record_correct_inputs(tmp_path):
    cfg=read(PROTOCOL);cfg.update(cells=8,parent_families=4,duration=280.02,samples=5,max_step=.005)
    folder=tmp_path/'source';output=tmp_path/'new'
    for p in [folder,output]:(p/'cases').mkdir(parents=True)
    cfg['parent_root']=str(folder);tasks=[t for t in plan(cfg) if t['sign']=='plus' and t['variant']=='Radau_tighter']
    for t in tasks:
        path=folder/'cases'/f"{t['parent']}.npz"
        if not path.exists():np.savez_compressed(path,**parent(cfg,t['arm'] in ('maintained','withdrawn')))
        solve_job(t,cfg,output)
    held,withdrawn=[case(output,f'{a}-plus-Radau_tighter') for a in ['maintained','withdrawn']]
    assert np.array_equal(held['initial'],withdrawn['initial']) and np.array_equal(held['state'][0],withdrawn['state'][0])
    n=cfg['cells'];F=withdrawn['state'][:,4*n:5*n]/withdrawn['capacities']
    assert np.array_equal(withdrawn['input_occupancy'],F/(cfg['parameters']['Kd']+F))
    for j,u in zip(held['forced_sites'],held['forced_u']):assert np.all(held['input_occupancy'][:,j]==u)
    native,sham=[case(output,f'{a}-plus-Radau_tighter') for a in ['native','sham']]
    for k in ['times','state','internal_times','internal_state','input_occupancy']:assert np.array_equal(native[k],sham[k])
