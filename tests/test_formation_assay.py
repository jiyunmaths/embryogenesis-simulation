"""Paired random cues, unchanged dynamic ligand equations and formation readouts."""
import copy
from pathlib import Path
import numpy as np
import pytest
from embryo.formation_assay import VectorReception,activity_bands,cue_vector,observation,plan,population_summary,solve_segment,trajectory,wilson
from embryo.network_formation import case,initial,read
from test_network_formation import complex_jacobian

PROTOCOL=Path('docs/random_formation_protocol.json')


def test_saved_prospective_vectors_pair_across_amplitude_context_and_method():
    c=read(PROTOCOL)
    assert c['seeds']==list(range(11001,11013)) and c['amplitudes']==[.01,.02,.025,.03,.05,.1]
    for draw in c['draws']:
        expected=np.random.Generator(np.random.PCG64(draw['seed'])).standard_normal(c['cells'])
        assert np.array_equal(expected,draw['raw'])
        for a in c['amplitudes']:
            w,raw,z=cue_vector(c,draw['seed'],a)
            assert np.array_equal(w,1+a*(raw-raw.mean())) and w.min()>0
            assert abs(w.mean()-1)<1e-14
    tasks=plan(c,'suffix');assert len(tasks)==292 and sum(t['seed'] is None for t in tasks)==4
    assert len(plan(c,'prefix'))==292
    assert len({t['key'] for t in tasks})==292
    for stage in ['prefix','suffix']:
        assert all(t['stage']==stage for t in plan(c,stage))


@pytest.mark.parametrize('context',['local','well_mixed'])
def test_vector_gain_rhs_and_jacobian_match_independent_cell_equations_and_keep_pool_rhs(context):
    c=read(PROTOCOL);w,_,_=cue_vector(c,c['seeds'][0],.1);m=VectorReception(c,context,w);y=initial(c,context,'uniform');n=c['cells']
    y[:4*n]=np.tile([.4,.8,2.,.3],n);base=VectorReception(c,context,np.ones(n))
    d=m.rhs(0,y);b=base.rhs(0,y)
    assert np.array_equal(d[4*n:],b[4*n:])
    for i in range(n):
        signal=y[4*n+(i if context=='local' else 0)]
        assert np.array_equal(d[4*i:4*i+4],m.base.cell.rhs(y[4*i:4*i+4],w[i]*signal))
    assert np.allclose(m.jacobian(0,y),complex_jacobian(lambda z:m.rhs(0,z),y),rtol=1e-11,atol=1e-11)


def test_reject_unregistered_or_nonpositive_cues_instead_of_redrawing():
    c=read(PROTOCOL)
    with pytest.raises(ValueError):cue_vector(c,42,.03)
    with pytest.raises(ValueError):cue_vector(c,None,.03)
    with pytest.raises(ValueError):cue_vector(c,c['seeds'][0],100.)
    with pytest.raises(ValueError):VectorReception(c,'local',np.zeros(c['cells']))
    bad=copy.deepcopy(c);bad['draws'][0]['centered'][0]+=.01
    with pytest.raises(ValueError):cue_vector(bad,c['seeds'][0],.03)


def test_descriptive_bands_keep_coactivity_and_unassigned_profiles_without_forcing_binary_fates():
    z=np.array([[0.,1.],[1.,0.],[.5,.75],[.2,.2],[.1,.8],[.8,.1],[.25,.25]])
    assert activity_bands(z).tolist()==[0,1,2,3,0,1,2]
    assert np.all(activity_bands(np.full((16,2),.5))==2)


def test_opposing_contrast_requires_both_ranges_and_all_late_covariances():
    c=read(PROTOCOL);n=c['cells'];B=VectorReception(c,'well_mixed',np.ones(n)).base.cell.upper_bounds
    times=np.array([0.,10.,80.,90.,100.]);y=np.tile(initial(c,'well_mixed','uniform'),(len(times),1));x=y[:,:4*n].reshape(-1,n,4)
    x[:,:,0]=np.tile([.01,.9],n//2)*B[0];x[:,:,1]=np.tile([.95,.01],n//2)*B[1]
    d=dict(times=times,state=y);o=observation(d,'well_mixed',c)
    assert o['formed'] and o['final_band_counts']==[8,8,0,0]
    x[-2,:,:2]=[.5*B[0],.5*B[1]]
    assert not observation(d,'well_mixed',c)['formed']
    x[:,:,:2]=[.5*B[0],.5*B[1]]
    o=observation(d,'well_mixed',c);assert not o['formed'] and o['final_band_counts']==[0,0,16,0]


def test_wilson_limits_and_seed_level_pairing_do_not_use_cells_as_replication_units():
    assert wilson(0,12)[0]==pytest.approx(0.) and wilson(12,12)[1]==pytest.approx(1.)
    assert wilson(6,12)[0]==pytest.approx(1-wilson(6,12)[1])
    c=dict(variants={'BDF':{}},amplitudes=[.03],contexts=['local','well_mixed'],seeds=[1,2],cells=16)
    rows=[dict(variant='BDF',sigma=.03,context=context,seed=seed,formed=(context=='well_mixed' or seed==1),final_band_counts=[3,0,13,0]) for context in c['contexts'] for seed in c['seeds']]
    summary,paired=population_summary(rows,c)
    assert all(r['total_draws']==2 for r in summary)
    assert paired[0]['both']==1 and paired[0]['shared_only']==1 and paired[0]['local_minus_shared']==-.5


def test_short_two_segment_fork_keeps_state_and_budgets_exact_and_restores_equal_reception(tmp_path):
    c=read(PROTOCOL);c.update(duration=.04,samples=9,max_step=.005);c['cue']['end']=.02;(tmp_path/'cases').mkdir()
    a=next(t for t in plan(c,'prefix') if t['context']=='local' and t['variant']=='BDF' and t['seed']==c['seeds'][0] and t['sigma']==.03)
    b=next(t for t in plan(c,'suffix') if t['stem']==a['stem'])
    solve_segment(a,c,tmp_path);solve_segment(b,c,tmp_path);p=case(tmp_path,a['key']);q=case(tmp_path,b['key'])
    assert np.array_equal(p['state'][-1],q['initial']) and np.array_equal(q['initial'],q['internal_state'][0])
    assert np.array_equal(q['active_weights'],np.ones(c['cells'])) and np.array_equal(p['active_weights'],p['weights'])
    assert np.array_equal(p['raw_draw'],q['raw_draw']) and np.array_equal(p['centered_draw'],q['centered_draw'])
    d=trajectory(tmp_path,b);assert len(d['times'])==9 and np.all(np.diff(d['internal_times'])>0)
