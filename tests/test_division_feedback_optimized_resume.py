"""Resume grid, conservative reporting and unchanged scientific equations."""
from copy import deepcopy
import importlib.util
import json
from pathlib import Path
import numpy as np
import pytest

REPO=Path(__file__).parents[1]
HERE=REPO/'archive/study-runs/2026-11-06-division-feedback-1203-optimized-resume'
OLD=HERE.with_name('2026-11-06-division-feedback-1203-launch-recovery')
spec=importlib.util.spec_from_file_location('resume_adapter_tests',HERE/'adapter.py')
A=importlib.util.module_from_spec(spec);spec.loader.exec_module(A)


def test_science_configuration_and_independent_audits_are_preserved():
    before=json.loads((OLD/'experiment.json').read_text());after=json.loads((HERE/'experiment.json').read_text())
    assert after['resume_of']==before['root'] and after['root']!=before['root']
    assert {k:v for k,v in after.items() if k not in ('root','resume_of','speed_benchmark')}=={
        k:v for k,v in before.items() if k!='root'}
    for name in ('audit.py','reference.py','worker.py'):
        assert (HERE/name).read_bytes()==(OLD/name).read_bytes()
    old=(OLD/'run.py').read_text();new=(HERE/'run.py').read_text()
    first='            quality=sim.audit();';last='            if branch==\'division\':'
    assert old[old.index(first):old.index(last)]==new[new.index(first):new.index(last)]
    assert 'Candidate as FormationDivisionGpu' in new
    assert 'if (offset+k)%every==0:' in new
    assert 'if k and (offset+k)%checkpoint_every==0' in new


def test_history_trim_keeps_an_exact_complete_prefix_without_mutation():
    history=[dict(time=t,values=[i]) for i,t in enumerate(np.arange(5)*.15)]
    original=deepcopy(history);prefix=A.prefix_history(history,.3)
    assert prefix==history[:3] and history==original
    prefix[-1]['values'][0]=-1
    assert history==original


@pytest.mark.parametrize('times,cut',[( [0.,.3],.3),([0.,.15,.15,.3],.3),([0.,.15,.3],.31)])
def test_history_trim_rejects_missing_duplicate_or_unaligned_observations(times,cut):
    with pytest.raises(ValueError):A.prefix_history([dict(time=t) for t in times],cut)


def stop_record():
    return dict(state='terminated_by_user',last_saved_progress=dict(state='gpu_running',time=21.6),
                latest_checkpoint=dict(time=20.7,active_divisions=0))


def test_prefix_extrema_are_valid_bounds_not_invented_measurements():
    high,low=A.prefix_screen_bounds(stop_record(),20.7)
    assert high==np.nextafter(.05,0.) and high<.05 and low==4.


@pytest.mark.parametrize('change',['state','past','active'])
def test_prefix_bounds_require_a_user_stop_after_an_intact_checkpoint(change):
    record=stop_record()
    if change=='state':record['state']='failed'
    if change=='past':record['last_saved_progress']['time']=20.
    if change=='active':record['latest_checkpoint']['active_divisions']=1
    with pytest.raises(ValueError):A.prefix_screen_bounds(record,20.7)


def row():
    return dict(time=20.85,ids=[1,2],addresses=['a','b'],dividing_ids=[],profiles={'p':[1,-1]},
        volumes=[1.,1.],delta=[[-1.,1.],[1.,-1.]],polarity=[[0.,0.,1.],[0.,0.,1.]],axis_ratio=1.2,
        paths={str(k):dict(concentrations=[[[1.,2.],[2.,1.],[1.,1.]]]) for k in (1,2)})


def test_overlap_audit_accepts_identical_states_and_tracks_all_metrics():
    reference=row();record=dict(overlap_rows=[reference],overlap_checked=[],overlap_maximum={})
    A.overlap_check(deepcopy(reference),record,{'prefix':1e-5})
    assert record['overlap_checked']==[20.85]
    assert len(record['overlap_maximum'])==5 and max(record['overlap_maximum'].values())==0.


@pytest.mark.parametrize('change',['chemistry','transport','identity'])
def test_overlap_audit_rejects_method_drift_or_label_changes(change):
    reference=row();current=deepcopy(reference)
    if change=='chemistry':current['paths']['2']['concentrations'][0][0][0]*=1.01
    if change=='transport':current['delta'][0][0]*=1.01
    if change=='identity':current['profiles']['p'][0]=-1
    record=dict(overlap_rows=[reference],overlap_checked=[],overlap_maximum={})
    with pytest.raises(FloatingPointError):A.overlap_check(current,record,{'prefix':1e-5})


def test_original_class_and_candidate_remain_distinct():
    assert A.Candidate.numerical_backend!=A.MemoryProliferationGpu.numerical_backend
    assert A.Candidate.step is not A.MemoryProliferationGpu.step
    assert A.BENCH==REPO/'archive/benchmarks/2026-11-06-development-speed'
