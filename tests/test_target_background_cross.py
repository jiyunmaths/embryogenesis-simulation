"""Factor partition, exact trajectory reuse and finite-window factorial readouts."""
import copy
import numpy as np
import pytest
from embryo.network_formation import read,case,digest
from embryo.target_background_cross import PROTOCOL,plan,prepare,solve_job,reuse,contrast
from test_opposing_input_withdrawal import parent


def fixture():
    cfg=read(PROTOCOL);cfg.update(cells=8,parent_families=4);a=parent(cfg,False);b=copy.deepcopy(a)
    n=cfg['cells'];b['state'][0,:4*n]*=.9;b['internal_state']=b['state'].copy()
    # All ligand changes retain the background's complete amount identity.
    delta=.002;b['state'][0,4*n:5*n]+=delta;b['state'][0,-2]+=n*delta;b['internal_state']=b['state'].copy()
    return cfg,a,b


def test_fixed_factorial_tasks_reuse_diagonals_and_only_integrate_hybrids():
    cfg=read(PROTOCOL);tasks=plan(cfg)
    assert len(tasks)==32 and sum(t['reused'] for t in tasks)==16
    assert sum(not t['reused'] for t in tasks)==16
    assert {t['arm'] for t in tasks if not t['reused']}=={'switched_native','native_remodeled'}
    for t in tasks:
        assert t['reused']==(t['target_donor']==t['background_donor'])
    assert cfg['source_index']==0 and cfg['start_time']==280. and cfg['duration']==370. and cfg['late_window']==20.


def test_hybrid_copies_only_target_gnre_and_keeps_every_ligand_amount_and_budget_from_background():
    cfg,a,b=fixture();n=cfg['cells'];ids=a['targets'];other=np.setdiff1d(np.arange(n),ids)
    y=prepare(b,a,cfg)['state'];x=y[:4*n].reshape(n,4)
    assert np.array_equal(x[ids],b['state'][0,:4*n].reshape(n,4)[ids])
    assert np.array_equal(x[other],a['state'][0,:4*n].reshape(n,4)[other])
    assert np.array_equal(y[4*n:],a['state'][0,4*n:])
    y2=prepare(a,b,cfg)['state'];assert np.array_equal(y2[4*n:],b['state'][0,4*n:])
    for z in [y,y2]:
        assert z[4*n:5*n].sum()-cfg['parent_families']*cfg['initial_ligand_concentration']-z[-2]+z[-1]==pytest.approx(0.,abs=1e-15)
    assert np.array_equal(prepare(a,a,cfg)['state'],a['state'][0])
    assert np.array_equal(prepare(b,b,cfg)['state'],b['state'][0])


def test_sources_must_share_structure_and_starting_time_not_endpoint():
    cfg,a,b=fixture()
    for k in ['capacities','conductances','family','targets']:
        bad=copy.deepcopy(b);bad[k].flat[0]+=1
        with pytest.raises(ValueError):prepare(a,bad,cfg)
    bad=copy.deepcopy(b);bad['times'][0]=370.
    with pytest.raises(ValueError):prepare(a,bad,cfg)
    badcfg=copy.deepcopy(cfg);badcfg['source_index']=-1
    with pytest.raises(ValueError):prepare(a,b,badcfg)


def test_context_contrast_uses_all_late_observations_and_preserves_subthreshold_effects():
    a=np.zeros((4,4));b=np.full((4,4),.02);late=np.array([False,True,True,True])
    o=contrast(a,b,np.ones(4),late,.01)
    assert o['persistently_resolved'] and o['final_distance']==pytest.approx(.02)
    b[-2]=0.;o=contrast(a,b,np.ones(4),late,.01)
    assert not o['persistently_resolved'] and o['late_minimum_distance']==0. and o['late_maximum_distance']==pytest.approx(.02)


def test_reuse_is_a_reference_receipt_and_never_an_integration(tmp_path):
    cfg,a,b=fixture();parentdir=tmp_path/'parent';new=tmp_path/'new'
    for p in [parentdir,new]:(p/'cases').mkdir(parents=True)
    cfg['parent_root']=str(parentdir);t=next(t for t in plan(cfg) if t['arm']=='native_native')
    src=parentdir/'cases'/f"{t['background_donor']}.npz";np.savez_compressed(src,**a)
    meta=src.with_suffix('.json');meta.write_text('{}\n')
    old={t['background_donor']:dict(solver=cfg['variants'][t['variant']])}
    r=reuse(t,cfg,new,old);dst=new/'cases'/f"{t['key']}.npz"
    assert dst.is_symlink() and dst.resolve()==src.resolve() and digest(dst)==digest(src)==r['sha256']
    assert r['reused'] and not r['integration_performed'] and r['seconds']==0.
    with pytest.raises(ValueError):solve_job(t,cfg,new)
    with pytest.raises(ValueError):reuse(t,cfg,new,old)


def test_short_hybrid_run_preserves_partition_and_natural_inputs(tmp_path):
    cfg,a,b=fixture();cfg.update(duration=280.02,samples=5,max_step=.005)
    folder=tmp_path/'parent';output=tmp_path/'new'
    for p in [folder,output]:(p/'cases').mkdir(parents=True)
    cfg['parent_root']=str(folder);t=next(t for t in plan(cfg) if t['arm']=='switched_native' and t['sign']=='plus' and t['variant']=='Radau_tighter')
    for key,s in [(t['target_donor'],b),(t['background_donor'],a)]:np.savez_compressed(folder/'cases'/f'{key}.npz',**s)
    record=solve_job(t,cfg,output);d=case(output,t['key']);n=cfg['cells'];F=d['state'][:,4*n:5*n]/d['capacities']
    assert np.array_equal(d['initial'],prepare(b,a,cfg)['state']) and np.array_equal(d['initial'],d['internal_state'][0])
    assert np.array_equal(d['input_occupancy'],F/(cfg['parameters']['Kd']+F))
    assert record['integration_performed'] and not record['reused'] and record['solver']==cfg['variants'][t['variant']]
