"""Independent numerical-confirmation provenance and complete-difference tests."""
import copy
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response.local_profile_challenge_accuracy_audit import (
    compare_original,original_provenance,
)
from benchmarks.stage_response.local_profile_challenge_audit import (
    bounds,compare_output,FLAG_NAMES,sha,
)
from benchmarks.stage_response.local_profile_challenge_accuracy import (
    compare_original as producer_comparison,
)
from benchmarks.stage_response.local_profile_challenge import plan,CaseStore

ROOT=Path(__file__).resolve().parents[1]


def configuration():
    return json.loads((ROOT/'docs/local_profile_challenge_accuracy_protocol.json').read_text())


def test_complete_old_new_difference_schema_matches_and_detects_each_category(tmp_path):
    cfg=configuration();cfg.update(cells=4,populations=2)
    before=tmp_path/'old';after=tmp_path/'new'
    for root in [before,after]:(root/'cases').mkdir(parents=True)
    cfg['accuracy_original']['root']=str(before);B=bounds(cfg['parameters']);records=[]
    for task in plan(cfg):
        key=task['key'];records.append(dict(key=key))
        for root,shift in [(before,0.),(after,2e-6)]:
            state=np.zeros((2,30));state[-1,0]=B[0]*shift
            windows=np.zeros((3,4,2));windows[-1,0,0]=B[0]*shift
            np.savez_compressed(root/'cases'/(key+'.npz'),state=state,window_GN=windows,signal=np.zeros((2,4)))
    out={k:np.zeros((2,2,2,2),bool).tolist() for k in [*FLAG_NAMES,'source_sensitive']}
    out['codes']=np.zeros((2,2,3,5,2,4),int).tolist()
    out['robust']={k+'_both':np.zeros((2,2,2),bool).tolist() for k in FLAG_NAMES}
    out['robust']['eligible']=np.ones((2,2),bool).tolist()
    old=dict(readouts=copy.deepcopy(out),cases=records);new=copy.deepcopy(old)
    for k in [*FLAG_NAMES,'source_sensitive']:new['readouts'][k][0][0][0][0]=True
    for k in new['readouts']['robust']:new['readouts']['robust'][k]=np.logical_not(new['readouts']['robust'][k]).tolist()
    new['readouts']['codes'][0][0][0][0][0][0]=1
    (before/'result.json').write_text(json.dumps(old))
    own=compare_original(cfg,after,new)
    produced=producer_comparison(cfg,new,CaseStore(after),old,CaseStore(before));checks=[]
    compare_output(lambda name,value,limit=0:checks.append((name,value<=limit)),'comparison',produced,own)
    assert all(v for k,v in checks),[k for k,v in checks if not v]
    assert len(own['cases'])==40 and own['max_normalized_path']==2e-6
    assert own['max_normalized_window']==2e-6
    assert all(own['categorical_mismatches'][k] for k in ['codes',*FLAG_NAMES,'source_sensitive'])
    assert all(own['robust_mismatches'].values())
    assert not any('passed' in row for row in own['cases'])


def original_fixture(tmp_path):
    cfg=configuration();old=copy.deepcopy(cfg);old.pop('accuracy_original')
    for key in old['solvers']:old['solvers'][key].update(rtol=1e-9,atol=1e-11)
    failure=dict(name='solver_path',value=2.2278734422934324e-6,limit=1e-6,passed=False)
    files={'registration.json':old,'result.json':dict(complete=True,numerical_pass=False,numerical_checks=[failure]),
        'independent_audit.json':dict(qualified=False,numerical_pass=False,checks=[dict(passed=True)],numerical_checks=[failure]),
        'sources.json':{}}
    for name,value in files.items():(tmp_path/name).write_text(json.dumps(value))
    manifest={'files':{name:sha(tmp_path/name) for name in files}}
    (tmp_path/'manifest.json').write_text(json.dumps(manifest))
    cfg['accuracy_original']=dict(root=str(tmp_path),hashes={name:sha(tmp_path/name) for name in [*files,'manifest.json']})
    return cfg


def test_expected_original_failure_is_preserved_and_all_manifest_files_checked(tmp_path):
    cfg=original_fixture(tmp_path);checks=[]
    check=lambda name,value,limit=0:checks.append((name,value<=limit))
    original_provenance(cfg,check)
    assert all(v for k,v in checks),[k for k,v in checks if not v]
    (tmp_path/'result.json').write_text(json.dumps(dict(complete=True,numerical_pass=True,numerical_checks=[])))
    checks.clear();original_provenance(cfg,check)
    assert any(not v for k,v in checks if 'manifest/result.json' in k)
    assert any(not v for k,v in checks if 'producer_failed_path_only' in k)


def test_relaxed_threshold_or_changed_cue_cannot_qualify_as_accuracy_only(tmp_path):
    cfg=original_fixture(tmp_path)
    for key in ['gate','cue']:
        wrong=copy.deepcopy(cfg)
        if key=='gate':wrong['limits']['normalized_solver_path']*=3
        else:wrong['high_offset']*=2
        checks=[];original_provenance(wrong,lambda name,value,limit=0:checks.append(value<=limit))
        assert not all(checks)
