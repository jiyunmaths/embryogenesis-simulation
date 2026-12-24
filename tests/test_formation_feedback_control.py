"""Manufactured feedback interventions, Jacobians and exact parent-prefix replay."""
import copy,json
from pathlib import Path
import numpy as np
import pytest
from numpy.testing import assert_allclose
from embryo.formation_feedback_control import ARMS,Ensemble,Equations,constants,reference,simulate,terms
from embryo.progenitor_formation import initial_profiles,simulate as parent_simulate
from benchmarks.stage_response.formation_feedback_control import classify,paired

ROOT=Path(__file__).parents[1]
CFG=json.loads((ROOT/'docs/formation_feedback_control_protocol.json').read_text())
PARENT=json.loads((ROOT/'docs/progenitor_formation_protocol.json').read_text())

def small():
    cfg=copy.deepcopy(CFG);cfg.update(cells=4,populations=2,duration=.2,noise_stop=.1,fine_step=.0025,sample_interval=.02,readout_window=.04,readout_times=[.1,.15,.2])
    cfg['batches']=[dict(ids=[0,1],noise_seed=31,bridge_seed=93)]
    initial=dict(x=np.broadcast_to(cfg['initial_cell'],(2,4,4)).copy(),F=np.full((2,4),cfg['initial_ligand']),ids=np.arange(2))
    initial['initial_total']=initial['F'].sum(-1)
    return cfg,initial

def offroot(cfg,initial):
    a={k:v.copy() for k,v in initial.items()};B=np.array([2.202,1.856,5.6,1.])
    a['x']*=np.array([.7,1.1,.85,.8]);a['x'][:,:,0]*=np.linspace(.8,1.2,cfg['cells']);a['F']*=np.linspace(.8,1.2,cfg['cells']);a['initial_total']=a['F'].sum(-1)
    return a

def test_all_interventions_preserve_baseline_root_production_and_drift():
    cfg,initial=small();ens=Ensemble(cfg,initial,[0,1]);t=terms(cfg,ens.x,ens.F)
    for k in [0,1,2,3,4,5,6,7,8]:assert_allclose(t[k][0],t[k][1],atol=0,rtol=0);assert_allclose(t[k][0],t[k][2],atol=0,rtol=0)
    for arm in ARMS:
        y=np.r_[initial['x'][0].ravel(),initial['F'][0],np.zeros(2*cfg['cells']+2)]
        assert abs(Equations(cfg,arm).evaluate(y)[0][:5*cfg['cells']]).max()<1e-14

@pytest.mark.parametrize('arm',ARMS)
def test_modified_drift_matches_separate_cell_reference_offroot(arm):
    cfg,initial=small();initial=offroot(cfg,initial);ens=Ensemble(cfg,initial,[0,1]);pg,dg,pn,dn,pr,dr,de,dF,q=terms(cfg,ens.x,ens.F);ci=ARMS.index(arm)
    dx=np.stack([pg-dg,pn-dn,pr-dr,de],-1)
    for pi in range(2):
        y=np.r_[initial['x'][pi].ravel(),initial['F'][pi],np.zeros(2*cfg['cells']+2)]
        expected=Equations(cfg,arm).evaluate(y)[0]
        assert_allclose(np.r_[dx[ci,pi].ravel(),dF[ci,pi]],expected[:5*cfg['cells']],rtol=3e-14,atol=3e-15)
        assert_allclose(expected[-2:], [q[ci,pi].sum(),cfg['ligand_parameters']['kdf']*initial['F'][pi].sum()],atol=1e-17)

@pytest.mark.parametrize('arm',ARMS)
def test_full_analytic_jacobian_matches_finite_difference_offroot(arm):
    cfg,initial=small();initial=offroot(cfg,initial);n=cfg['cells'];y=np.r_[initial['x'][0].ravel(),initial['F'][0],np.zeros(2*n+2)];eq=Equations(cfg,arm)
    f,J=eq.evaluate(y);numeric=np.column_stack([(eq.evaluate(y+np.eye(len(y))[j]*1e-6)[0]-eq.evaluate(y-np.eye(len(y))[j]*1e-6)[0])/(2e-6) for j in range(len(y))])
    assert_allclose(J,numeric,atol=3e-9,rtol=1e-7)


def test_source_constant_still_evolves_ligand_and_preserves_total_budget():
    cfg,initial=small();initial=offroot(cfg,initial);data=simulate(cfg,initial,cfg['batches'][0],noise=False)
    assert not np.array_equal(data['ligand'][0,0,1],initial['F'])
    residual=data['ligand'].sum(-1)-initial['initial_total']-data['production']+data['degradation']
    assert abs(residual).max()<1e-15
    assert (data['last_noise_on']==False).all() and(data['last_xi']==0).all()


def test_new_coarse_intact_replays_original_fine_prefix_bitwise():
    cfg,initial=small();parent=copy.deepcopy(PARENT)
    for key in ['cells','populations','duration','noise_stop','sample_interval','readout_window','readout_times']:parent[key]=cfg[key]
    parent['fine_step']=2*cfg['fine_step'];pinitial=initial_profiles(parent)
    new=simulate(cfg,initial,cfg['batches'][0]);old=parent_simulate(parent,pinitial,cfg['batches'][0])
    for key in ['state','ligand','block_GN','production','degradation','window_GN']:
        assert np.array_equal(new[key][1,:,0],old[key][0,:,0,2,0]),key
    for key in ['hits','correction','upper_hits']:
        assert np.array_equal(new[key][1,0],old[key][0,0,2,0]),key
    assert np.array_equal(new['last_xi'][1],old['last_xi'][0])


def test_conditional_bridge_stream_marks_and_pairing_are_explicit():
    cfg,initial=small();data=simulate(cfg,initial,cfg['batches'][0]);b=cfg['batches'][0]
    r=np.random.Generator(np.random.PCG64(b['noise_seed']));z=np.random.Generator(np.random.PCG64(b['bridge_seed']))
    for k in range(round(cfg['noise_stop']/(2*cfg['fine_step']))):xi=r.standard_normal((2,4,3));zeta=z.standard_normal((2,4,3))
    assert np.array_equal(data['last_xi'][1,0],xi)
    assert np.array_equal(data['last_bridge'][0],zeta)
    assert np.array_equal(data['last_xi'][0,0],(xi-zeta)/np.sqrt(2))
    assert (data['last_xi'][:,1:]==0).all() and(data['last_bridge'][1:]==0).all()


def test_offroot_adaptive_solvers_agree_and_cover_all_interventions():
    cfg,initial=small();initial=offroot(cfg,initial)
    for arm in ARMS:
        a,b=[reference(cfg,initial,0,arm,method) for method in ['BDF','Radau']]
        assert a['success'] and b['success'];assert_allclose(a['state'],b['state'],atol=5e-9,rtol=1e-8)


def test_classification_keeps_partial_profiles_and_reports_each_step_mismatch():
    cfg,initial=small();data=simulate(cfg,initial,cfg['batches'][0],noise=False)
    data['window_GN'][0,0,1,0,0]=[.01*2.202,.99*1.856]
    result,_=classify(cfg,data)
    assert len(result['mismatches']['cell_bands'])==1
    assert result['mismatches']['cell_bands'][0]['arm']=='source_constant'
    assert result['rows'][1]['steps'][0]['band_fractions'][0][0]>0
    assert result['rows'][1]['steps'][0]['retained_count']==0
    assert not paired(np.zeros(24))['resolved']


def test_nonaligning_clock_is_rejected():
    cfg,initial=small();cfg['duration']=.203
    with pytest.raises(ValueError,match='align'):simulate(cfg,initial,cfg['batches'][0])
