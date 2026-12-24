"""Paircluster effect accounting and producer guards on manufactured data."""
import copy
import json

import numpy as np
import pytest

from embryo.formation_history_replay import simulate
from embryo.communication_formation import simulate as old_simulate
from benchmarks.stage_response.formation_history_replay import (self_checks,source_checks,
    merge,produce_stage,sha)
from benchmarks.stage_response.formation_history_replay_readouts import summarize
from benchmarks.stage_response.communication_formation import homogeneous_reference
from tests.test_formation_history_replay import fixture
from tests.test_communication_formation_readouts import InlinePool,limits


def test_all_source_and_self_anchors_reject_false_inputs_and_states():
    cfg,batch=fixture();values=simulate(cfg,batch)
    assert all(row['passed'] for row in self_checks(values['donor_closed_shared'],values['self_replay']))
    assert all(row['passed'] for row in source_checks(cfg,values))
    values['cross_replay']['sample_old_signal'][0,-1,0,0,0]+=.01
    assert any(not row['passed'] for row in source_checks(cfg,values))
    values['self_replay']['state'][0,-1,0,0,0,0]+=.01
    assert any(not row['passed'] for row in self_checks(values['donor_closed_shared'],values['self_replay']))


def test_pair_cluster_effect_uses_twelve_pair_means_and_preserves_all_receivers():
    cfg,batch=fixture();data=simulate(cfg,batch);cfg['populations']=24
    generated={role:copy.deepcopy(value) for role,value in data.items()}
    generated['common']=copy.deepcopy(data['cross_replay'])
    # Manufacture a cohort of12pairs. Six pairs have two successes, six none.
    for role,value in generated.items():
        W=value['window_GN'];value['window_GN']=np.broadcast_to(W[:,:,:,:1],(2,3,2,24,6,2)).copy()
        value['window_GN'][:]=[1.,1.]
        if role in ['donor_closed_shared','self_replay']:
            value['window_GN'][:,:,0,:12,:2]=[0.,1.8]
            value['window_GN'][:,:,0,:12,2:4]=[2.1,0.]
    result=summarize(cfg,generated)
    contrast=next(row for row in result['effects'] if row['first']=='cross_replay' and row['second']=='donor_closed_shared')
    row=contrast['clocks'][0]
    assert row['receivers']==24 and row['independent_pair_clusters']==12
    assert row['pair_mean_differences']==[-1.]*6+[0.]*6
    assert row['pair_cluster_standard_error']==pytest.approx(np.std([1.]*6+[0.]*6,ddof=1)/np.sqrt(12))
    assert row['paired_mean']==-.5 and contrast['resolved_both_clocks']
    assert len(result['robust_rows'])==8


def test_merge_retains_global_source_and_pair_ids_and_old_input_axis(tmp_path):
    cfg,batch=fixture();cfg['populations']=4;cfg['permutation']=[1,0,3,2];cfg['pair_ids']=[0,0,1,1]
    cfg['batches']=[batch,dict(batch,ids=[2,3],noise_seed=batch['noise_seed']+1,bridge_seed=batch['bridge_seed']+1)]
    for bi,b in enumerate(cfg['batches']):
        data=simulate(cfg,b)['cross_replay'];np.savez_compressed(tmp_path/f'cross_replay-batch-{bi}.npz',**data)
    joined=merge(tmp_path,cfg,'cross_replay')
    assert joined['ids'].tolist()==[0,1,2,3]
    assert joined['donor_ids'].tolist()==[1,0,3,2]
    assert joined['pair_ids'].tolist()==[0,0,1,1]
    assert joined['sample_old_signal'].shape[3]==4


def test_failed_self_anchor_blocks_all_scientific_contrasts(tmp_path,monkeypatch):
    import benchmarks.stage_response.formation_history_replay as runner
    cfg,batch=fixture();fresh=tmp_path/'fresh';comm=tmp_path/'communication';fresh.mkdir();(comm/'formation').mkdir(parents=True)
    np.savez_compressed(fresh/'formation.npz',**old_simulate(cfg,batch,'shared'))
    np.savez_compressed(comm/'formation/common.npz',**old_simulate(cfg,batch,'common'))
    commhashes={}
    for method in ['BDF','Radau']:
        filename=f'formation/reference-shared-{method}.npz'
        np.savez_compressed(comm/filename,**homogeneous_reference(cfg,'shared',method));commhashes[filename]=sha(comm/filename)
    commhashes['formation/common.npz']=sha(comm/'formation/common.npz')
    cfg.update(limits=limits(),workers=1,references={'fresh':{'root':str(fresh),'hashes':{'formation.npz':sha(fresh/'formation.npz')}},
        'communication':{'root':str(comm),'hashes':commhashes}})
    original=simulate
    def altered(cfg,batch,progress):
        values=original(cfg,batch,progress);values['self_replay']['state'][0,-1,0,0,0,0]+=.1
        return values
    monkeypatch.setattr(runner,'ProcessPoolExecutor',InlinePool);monkeypatch.setattr(runner,'simulate',altered)
    result=produce_stage(cfg,tmp_path/'study')
    assert result['complete'] and not result['numerical_pass']
    assert 'effects' not in result and 'observations' not in result
    assert not json.loads((tmp_path/'study/history_replay/anchors.json').read_text())['passed']
