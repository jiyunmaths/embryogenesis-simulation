"""Independent history, identical wave/physics, and strictly scoped control reuse."""
from copy import deepcopy
import importlib.util
import inspect
from pathlib import Path

import numpy as np
import pytest

REPO=Path(__file__).resolve().parents[1]
HERE=REPO/'archive/study-runs/2026-11-05-whole-generation-1202'
spec=importlib.util.spec_from_file_location('whole_generation_replication',HERE/'run.py');C=importlib.util.module_from_spec(spec);spec.loader.exec_module(C)
OLD=HERE.with_name('2026-11-04-whole-generation-recovery')
oldspec=importlib.util.spec_from_file_location('accepted_whole_worker',OLD/'run.py');P=importlib.util.module_from_spec(oldspec);oldspec.loader.exec_module(P)


def test_worker_physics_and_full_reference_audits_are_preserved():
    assert inspect.getsource(C.gpu_worker).replace('h{HISTORY}_','h1203_')==inspect.getsource(P.gpu_worker)
    for name in ('audit.py','reference.py','worker.py'):assert (HERE/name).read_bytes()==(OLD/name).read_bytes()
    assert C.DUE==P.DUE and C.HISTORY==1202 and P.HISTORY==1203
    assert C.ROOT!=P.ROOT and C.ENTRY!=P.ENTRY and C.BASE!=P.BASE


def test_exact_same_address_schedule_and_source_clocks():
    jobs,refs=C.inventory();source=C.R.read(C.SOURCE/'protocol.json')
    assert len(jobs)==4 and len(refs)==16
    for j in jobs:
        old=next(v for v in source['jobs'] if v['clock']==j['clock'])
        assert j['history']==1202 and j['mechanical_config']['seed']==1202
        assert j['mechanical_config']==dict(old['mechanical_config'],max_cells=64)
        assert j['key']==f'h1202_{j["branch"]}_{j["clock"]}'
        assert j['final_cells']==(64 if j['branch']=='division' else 32)
        assert j['event_count']==(63 if j['branch']=='division' else 31) and j['observation_count']==161
    assert {(r['method'],r['rtol'],r['atol'],r['max_step']) for r in refs}=={
        (m,t,t/100,.0046875) for m in ('Radau','BDF') for t in (1e-12,1e-13)}
    np.testing.assert_allclose(sorted(C.DUE.values()),16.5+.1*np.arange(32),rtol=0,atol=1e-14)


def test_only_disabled_control_metadata_is_normalized():
    old=C.R.read(C.BASE/'h1202_no_division_fine/initial-signature.json');new=deepcopy(old)
    new['post_spec'].update(condition='division',selected=C.ADDRESSES.copy(),division_due=C.DUE.copy());new['arrays']['due']['sha256']='new-declared-due-array'
    assert C.initial_state(old)==C.initial_state(new)
    assert old['post_spec']['selected']==['00000','00010'] # caller is not modified
    changed=deepcopy(new);changed['arrays']['phase_carry']['sha256']='changed-physical-state'
    assert C.initial_state(old)!=C.initial_state(changed)
    changed=deepcopy(new);changed['random_states']['rng']['state']['state']+=1
    assert C.initial_state(old)!=C.initial_state(changed)
    for update in (dict(condition='division'),dict(selected=['00000','00011']),dict(origin=16.1),dict(division_due={'00000':17.6,'00010':18.6})):
        bad=deepcopy(old);bad['post_spec'].update(update)
        with pytest.raises(AssertionError):C.initial_state(bad)


def test_source_is_aggregate_accepted_but_cellwise_failure_is_preserved():
    parent=C.R.read(C.ENTRY.parent/'assessment.json');review=C.R.read(C.BASE/'review.json')
    assert parent['aggregate_accepted'] and review['aggregate_accepted'] and not review['cell_specific_claims_qualified']
    for clock in ('fine','refined'):
        entry=C.R.read(C.ENTRY/clock/'history.json')[-1]
        assert entry['time']==16.2 and sorted(entry['addresses'])==C.ADDRESSES and not entry['dividing_ids']
        assert all(set(labels)=={0} for labels in entry['profiles'].values())
    text=(HERE/'study.py').read_text()
    assert 'source_cell_specific_claims_qualified=False' in text
    assert "status('actual_source_validation'" in text and "child('validate-source')" in text
    assert text.index("child('validate-source')")<text.index("child('gpu',job['key'])")


def test_failed_source_validation_stops_before_scientific_gpu(monkeypatch,tmp_path):
    import sys
    import subprocess
    monkeypatch.setitem(sys.modules,'run',C)
    spec=importlib.util.spec_from_file_location('whole_generation_coordinator',HERE/'study.py')
    S=importlib.util.module_from_spec(spec);spec.loader.exec_module(S)
    monkeypatch.setattr(S,'ROOT',tmp_path)
    protocol=dict(jobs=[dict(branch='division',key='planned-scientific-path')],references=[])
    monkeypatch.setattr(S.R,'read',lambda path: protocol if Path(path).name=='protocol.json' else dict(state='prepared'))
    monkeypatch.setattr(S.R,'verify',lambda value:None)
    states=[];calls=[]
    monkeypatch.setattr(S,'write',lambda path,value:states.append(value))
    def failed_validation(command,**kwargs):
        calls.append(command)
        assert command[-1]=='validate-source'
        raise subprocess.CalledProcessError(1,command)
    monkeypatch.setattr(S.subprocess,'run',failed_validation)
    with pytest.raises(subprocess.CalledProcessError):S.run()
    assert len(calls)==1 and states[-1]['state']=='failed'
    assert states[-1]['completed_new_paths']==0 and not states[-1]['passed']
