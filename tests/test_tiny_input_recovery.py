import importlib.util
import json
from pathlib import Path
import sys

import numpy as np
import pytest

HERE=Path(__file__).resolve().parents[1]/'archive/study-runs/2026-10-30-fresh-regulatory-tiny-input-recovery'


def load(name):
    sys.path.insert(0,str(HERE))
    try:
        spec=importlib.util.spec_from_file_location('memory_recovery_'+name,HERE/(name+'.py'))
        module=importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module
    finally:
        sys.path.pop(0)


def fixture_inventory(tmp_path):
    run=load('run')
    jobs=[j for j in run.T.design() if j['key'] in run.EXPECTED or
          (j['clock']=='fine' and j['level']=='tighter')]
    for job in jobs:
        if job['key'] in run.EXPECTED:continue
        folder=tmp_path/job['key'];folder.mkdir()
        (folder/'native.npz').write_bytes(b'preserved result fixture')
        result=dict(job=job,complete=True,passed=True,files={'native.npz':run.R.sha(folder/'native.npz')})
        (folder/'result.json').write_text(json.dumps(result))
    return run,dict(jobs=jobs)


def test_recovery_selects_only_six_missing_without_changing_completed_files(tmp_path):
    run,p=fixture_inventory(tmp_path)
    before={str(f):f.read_bytes() for f in tmp_path.rglob('*') if f.is_file()}
    complete,missing,pins=run.inventory(p,tmp_path)
    assert len(complete)==4 and len(pins)==8
    assert {j['key'] for j in missing}==run.EXPECTED
    assert before=={str(f):f.read_bytes() for f in tmp_path.rglob('*') if f.is_file()}


def test_recovery_rejects_changed_completed_data(tmp_path):
    run,p=fixture_inventory(tmp_path)
    next(tmp_path.glob('*/native.npz')).write_bytes(b'changed')
    with pytest.raises(AssertionError):run.inventory(p,tmp_path)


def test_recovery_rejects_unexpected_missing_case(tmp_path):
    run,p=fixture_inventory(tmp_path)
    p['jobs'][-1]=dict(p['jobs'][-1],key='unregistered_extra_case')
    with pytest.raises(AssertionError):run.inventory(p,tmp_path)


def test_independent_audit_reconstructs_internal_budget_and_rejects_tampering():
    from embryo.reference_streaming import InternalAudit
    review=load('review')
    internal=InternalAudit(1,1.)
    internal.observe(0.,np.array([2.,1.,1.,0.,0.,0.]))
    internal.observe(.5,np.array([2.,1.,1.25,0.,0.,0.]))
    record=dict(internal.record(),start=0.,end=1.)
    assert review.audit_internal(record,1,1.,.25)==.25
    with pytest.raises(AssertionError):
        review.audit_internal(dict(record,max_budget=0.),1,1.,.25)
    with pytest.raises(AssertionError):
        review.audit_internal(dict(record,minimum_amount=-1.),1,1.,.25)
    with pytest.raises(AssertionError):
        review.audit_internal(record,1,1.,.01)
