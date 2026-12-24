"""Manufactured end-to-end file schemas and gates, without a fresh-cohort run."""
import copy
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response.fresh_identity import (formation_checks,garden_checks,
    merge_formation,naive_initial,plan,stage_config)
from benchmarks.stage_response.fresh_identity_readouts import extract_initial,garden_readouts
from embryo.fresh_identity_formation import simulate
from embryo.identity_common_garden import solve_case

REPO=Path(__file__).parents[1]
CFG=json.loads((REPO/'docs/fresh_identity_protocol.json').read_text())


def manufactured():
    cfg=copy.deepcopy(CFG)
    cfg['formation'].update(cells=4,populations=2,fine_step=.0001,noise_stop=.02,duration=.04,
        sample_interval=.001,readout_window=.002,readout_times=[.02,.03,.04],
        batches=[dict(ids=[0],noise_seed=17,bridge_seed=19),dict(ids=[1],noise_seed=23,bridge_seed=29)])
    cfg['garden'].update(cells=4,populations=2,input_restore=.2,duration=.4,
        division_times=[.1,.3],segments=[0.,.1,.2,.3,.4],sample_interval=.01,
        readout_times=[.04,.2,.35,.4],readout_window=.02)
    return cfg


def batches(cfg,path):
    f=stage_config(cfg,'formation')
    for bi,batch in enumerate(f['batches']):np.savez_compressed(path/f'formation-batch-{bi}.npz',**simulate(f,batch))
    return merge_formation(path,cfg)


def test_registered_plan_has_exact_all_cell_and_canonical_control_counts():
    tasks=plan(CFG)
    assert len(tasks)==588 and len({task['key'] for task in tasks})==588
    assert sum(task['naive'] for task in tasks)==12
    assert {task['pi'] for task in tasks if not task['naive']}==set(range(24))
    assert len([task for task in tasks if task['pi']==0 and not task['naive']])==24


def test_batch_merge_axes_and_formation_gates_detect_corruption(tmp_path):
    cfg=manufactured();formation=batches(cfg,tmp_path)
    assert formation['state'].shape==(2,41,2,2,4,4)
    assert formation['initial_total'].shape==(2,2)
    assert formation['final_state'].shape==(2,2,2,4,4)
    assert np.array_equal(formation['ids'],[0,1])
    checks=formation_checks(cfg,formation)
    assert all(c['passed'] for c in checks),[c for c in checks if not c['passed']]
    changed=copy.deepcopy(formation);changed['production'][0,-1,0,1]+=.01
    failed=[c['name'] for c in formation_checks(cfg,changed) if not c['passed']]
    assert 'sampled_ligand_budget' in failed


def test_short_full_garden_schema_physics_and_all_cell_classification(tmp_path):
    cfg=manufactured();formation=batches(cfg,tmp_path);initial=extract_initial(cfg,formation);naive=naive_initial(cfg)
    (tmp_path/'cases').mkdir();g=stage_config(cfg,'garden')
    for task in plan(cfg):
        source=naive if task['naive'] else initial
        args=[task[k] for k in ['source_clock','pi','context','count','solver']]
        case,_=solve_case(g,source,*args)
        np.savez_compressed(tmp_path/'cases'/(task['key']+'.npz'),**case)
    checks=garden_checks(cfg,initial,naive,tmp_path)
    assert all(c['passed'] for c in checks),[c for c in checks if not c['passed']]
    precheck=json.loads((REPO/'docs/fresh_identity_precheck.json').read_text())
    classified=garden_readouts(cfg,initial,tmp_path,precheck)
    assert len(classified['readouts'])==48 and len(classified['naive_controls'])==12
    assert classified['solver_decision_disagreements']==0
    assert not classified['strong_flags'].any()  # No formed G/N source exists.
    # A per-cell gene-budget defect is caught even if other descendants cancel
    # its contribution to the corresponding ancestor's total.
    path=tmp_path/'cases/c0-00-common-divided-Radau.npz'
    with np.load(path) as data:case=dict(data)
    n=len(case['phase3_capacities']);case['phase3_state'][-1,7*n]+=.01;case['phase3_state'][-1,7*n+3]-=.01
    np.savez_compressed(path,**case)
    failed=[c['name'] for c in garden_checks(cfg,initial,naive,tmp_path) if not c['passed']]
    assert 'gene_budget' in failed
