"""Synthetic observations retain failed preparations and matched denominators."""
import copy
import json
from concurrent.futures import Future

import numpy as np
import pytest

from benchmarks.stage_response.communication_formation_readouts import observe,paired,checks
from benchmarks.stage_response.communication_formation import (anchor_checks,merge,
    homogeneous_reference,reference_checks,produce_stage,sha)
from embryo.communication_formation import simulate
from embryo.fresh_identity_formation import simulate as parent_simulate
from tests.test_communication_formation import fixture


def limits():
    return dict(relative_ligand_budget=1e-10,relative_gene_budget=1e-9,transport_zero_sum=1e-12,
        shared_spread=1e-12,noiseoff_root_motion=1e-6,fine_coarse_band_fraction=.03,
        fine_coarse_mean_GN=.03,projection_hit_fraction=.05,normalized_projection_rate=.005,
        retained_fraction_step_difference=.125,condition_decision_disagreements=0,
        window_reconstruction=1e-11,shared_anchor_state=1e-6,shared_anchor_window=1e-6,
        shared_anchor_counter=1e-8)


def test_all_context_gates_and_anchor_pass_on_manufactured_data():
    cfg,batch=fixture();parent=parent_simulate(cfg,batch)
    for context in cfg['contexts']:
        data=simulate(cfg,batch,context)
        results=checks(cfg,data,context,limits())
        assert all(item['passed'] for item in results),[item for item in results if not item['passed']]
        if context=='shared':assert all(row['passed'] for row in anchor_checks(cfg,data,parent,limits()))


def test_false_conservation_or_timestep_receipt_is_rejected():
    cfg,batch=fixture();data=simulate(cfg,batch,'local')
    data['gene_noise'][0,-1,0,0,0,0]+=.01
    assert any(not row['passed'] and row['name']=='sampled_gene_budget' for row in checks(cfg,data,'local',limits()))
    data=simulate(cfg,batch,'local');data['cell_transport'][0,-1,0,0,0]+=.01
    assert any(not row['passed'] and row['name']=='sampled_cell_ligand_budget' for row in checks(cfg,data,'local',limits()))


def test_observations_do_not_drop_failure_coexpression_or_clock_disagreement():
    cfg,batch=fixture();data=simulate(cfg,batch,'common');W=data['window_GN']
    B=np.array([2.202,1.856]);W[:]=B*.5
    W[:,:,0,0,:2]=[0.,1.8]
    W[:,:,0,0,2:4]=[2.1,0.]
    obs=observe(cfg,data)
    assert obs['retained_both_clocks'][0].tolist()==[True,False]
    assert obs['rows'][0]['preparations']==2
    assert obs['rows'][0]['retained_opposing_count']==1
    assert obs['rows'][0]['final_profile_counts']['C']==8
    W[1,-1,0,0,2]=[0.,0.]
    changed=observe(cfg,data)
    assert changed['individual_clock_mismatches']
    assert not changed['retained_both_clocks'][0,0]
    allobs={context:obs for context in cfg['contexts']};allobs['local']=changed
    rows=paired(cfg,allobs)
    assert len(rows['paired_rows'])==24
    assert len(rows['robust_rows'])==8
    assert any(row['context']=='local' and row['condition']=='noise_on' and row['retained_both_clocks_count']==0 for row in rows['robust_rows'])


def test_merge_uses_declared_axes_for_cell_budgets_and_receipts(tmp_path):
    cfg,batch=fixture();cfg['batches']=[dict(batch,ids=[0]),dict(batch,ids=[1])]
    for bi,b in enumerate(cfg['batches']):
        data=simulate(cfg,b,'common');np.savez_compressed(tmp_path/f'common-batch-{bi}.npz',**data)
    joined=merge(tmp_path,cfg,'common')
    assert joined['state'].shape[3]==2
    assert joined['gene_production'].shape[3]==2
    assert joined['sample_last_xi'].shape[2]==2
    assert joined['initial_total'].shape[1]==2
    assert joined['ids'].tolist()==[0,1]


def test_adaptive_homogeneous_references_agree_with_em_and_independent_jacobians():
    cfg,batch=fixture()
    for context in cfg['contexts']:
        data=simulate(cfg,batch,context)
        refs={method:homogeneous_reference(cfg,context,method) for method in ['BDF','Radau']}
        assert all(row['passed'] for row in reference_checks(cfg,data,refs,context,limits()))
        for ref in refs.values():
            J=ref['probe_jacobian'][0]
            assert J.shape==(9,9) and np.isfinite(J).all()
            assert abs(ref['state'][-1,4]*cfg['cells']-ref['initial_total']-ref['state'][-1,7]+ref['state'][-1,8])<1e-13


class InlinePool:
    def __init__(self,*args,**kwargs):pass
    def __enter__(self):return self
    def __exit__(self,*args):pass
    def submit(self,fn,*args):
        future=Future()
        try:future.set_result(fn(*args))
        except Exception as error:future.set_exception(error)
        return future


def test_failed_shared_anchor_prevents_new_context_production(tmp_path,monkeypatch):
    import benchmarks.stage_response.communication_formation as runner
    cfg,batch=fixture();parent=parent_simulate(cfg,batch)
    origin=tmp_path/'parent';origin.mkdir();np.savez_compressed(origin/'formation.npz',**parent)
    cfg.update(batches=[batch],workers=1,formation_limits=limits(),
        references={'fresh':{'root':str(origin),'hashes':{'formation.npz':sha(origin/'formation.npz')}}})
    visited=[]
    def altered(cfg,batch,context,progress):
        visited.append(context);data=simulate(cfg,batch,context)
        data['state'][0,-1,0,0,0,0]+=.1
        return data
    monkeypatch.setattr(runner,'ProcessPoolExecutor',InlinePool)
    monkeypatch.setattr(runner,'simulate',altered)
    with pytest.raises(RuntimeError,match='anchor failed'):produce_stage(cfg,tmp_path/'study')
    assert visited==['shared']
    result=json.loads((tmp_path/'study'/'formation'/'result.json').read_text())
    assert not result['complete'] and not result['numerical_pass'] and 'observations' not in result


def test_predeclared_paired_effect_decisions_are_not_equivalence():
    cfg,batch=fixture();cfg['populations']=24;data=simulate(dict(cfg,populations=2),batch,'common')
    obs=observe(dict(cfg,populations=2),data)
    base=copy.deepcopy(obs)
    base['retained']=np.zeros((2,2,24),bool);base['retained_both_clocks']=np.zeros((2,24),bool)
    base['counts']=np.zeros((2,3,2,24,4),int);base['codes']=np.zeros((2,3,2,24,6),int)
    allobs={context:copy.deepcopy(base) for context in cfg['contexts']}
    allobs['shared']['retained'][:,0,:12]=True
    rows=paired(cfg,allobs)
    contrast=next(row for row in rows['prespecified_effects'] if row['first']=='shared' and row['second']=='common')
    assert contrast['resolved_both_clocks'] and contrast['direction']==1
    allobs['shared']['retained'][1,0]=False
    rows=paired(cfg,allobs)
    assert rows['paired_effect_decision_disagreements']>0
    contrast=next(row for row in rows['prespecified_effects'] if row['first']=='shared' and row['second']=='common')
    assert not contrast['resolved_both_clocks']
