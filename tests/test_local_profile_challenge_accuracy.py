"""Tighter accuracy registration never changes physics or weakens old gates."""
import copy,json
from pathlib import Path
import numpy as np
import pytest
from benchmarks.stage_response.local_profile_challenge_accuracy import validate_accuracy,compare_original,source_names
from embryo.progenitor_formation import production_bounds
ROOT=Path(__file__).parents[1]
OLD=json.loads((ROOT/'docs/local_profile_challenge_protocol.json').read_text())
NEW=json.loads((ROOT/'docs/local_profile_challenge_accuracy_protocol.json').read_text())
FAILED=dict(complete=True,numerical_pass=False,numerical_checks=[dict(name='solver_path',passed=False,value=2.2278734422934324e-6,limit=1e-6)])

def test_only_two_declared_solver_tolerances_and_registration_prose_change():
    validate_accuracy(NEW,OLD,FAILED)
    for mutate in ['kinetics','cue','gate','source','solver']:
        cfg=copy.deepcopy(NEW)
        if mutate=='kinetics':cfg['parameters']['vsg2']+=.1
        elif mutate=='cue':cfg['low_gain']=.2
        elif mutate=='gate':cfg['limits']['normalized_solver_path']=3e-6
        elif mutate=='source':cfg['source']['sample_index']=-2
        else:cfg['solvers']['BDF']['rtol']=1e-10
        with pytest.raises(ValueError):validate_accuracy(cfg,OLD,FAILED)
    wrong=copy.deepcopy(FAILED);wrong['numerical_checks'].append(dict(name='relative_budget',passed=False))
    with pytest.raises(ValueError):validate_accuracy(NEW,OLD,wrong)


def test_source_snapshot_contains_all_frozen_original_dependencies_and_new_files():
    names=source_names(NEW);assert len(names)==len(set(names));assert 'benchmarks/stage_response/growing_local_formation_audit.py' in names
    assert 'docs/local_profile_challenge_protocol.json' in names and 'docs/local_profile_challenge_accuracy_protocol.json' in names
    for name in ['benchmarks/stage_response/local_profile_challenge_accuracy.py','tests/test_local_profile_challenge_accuracy.py','docs/local_profile_challenge_accuracy.md']:assert name in names and(ROOT/name).is_file()


def test_original_to_tighter_differences_are_complete_diagnostics_without_a_new_gate():
    cfg=copy.deepcopy(NEW);cfg.update(cells=4,populations=2);B=production_bounds(cfg['parameters']);fields=['codes','effective','held_effective','held_sustained','sham_stable','sham_unstable','recovered','persisted','coexpressed','other','unresolved','ineffective','ineligible','source_sensitive']
    out={key:np.zeros((2,2,2,2),bool).tolist() for key in fields};out['codes']=np.zeros((2,2,3,5,2,4),int).tolist();out['robust']={'effective_both':np.zeros((2,2,2),bool).tolist(),'eligible':np.ones((2,2),bool).tolist()};old=dict(readouts=copy.deepcopy(out));new=dict(readouts=copy.deepcopy(out));new['readouts']['effective'][0][0][0][0]=True
    class Store:
        def __init__(self,shift):self.shift=shift
        def readout_case(self,key):
            a=np.zeros((2,20));a[1,0]=B[0]*self.shift;w=np.zeros((3,4,2));w[1,0,0]=B[0]*self.shift
            return dict(state=a,window_GN=w)
    comparison=compare_original(cfg,new,Store(2e-6),old,Store(0.))
    assert len(comparison['cases'])==40;assert comparison['max_normalized_path']==2e-6;assert comparison['max_normalized_window']==2e-6
    assert comparison['categorical_mismatches']['effective']==[[0,0,0,0]];assert not comparison['robust_mismatches']['effective_both'];assert not any('passed' in row for row in comparison['cases'])
