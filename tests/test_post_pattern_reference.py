"""Exercise the new reference driver through all conservative birth epochs."""
import importlib.util
from pathlib import Path
import sys
import numpy as np
import pytest

ROOT=Path(__file__).resolve().parents[1]


@pytest.mark.parametrize('method',['Radau','BDF'])
def test_reference_driver_matches_archived_birth_and_budget_solution(tmp_path,method):
    def load(path,name):
        spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
    fixture=load(Path(__file__).with_name('test_regulatory_impulse.py'),'post_ref_fixture')
    old=fixture.load('run');source,dest,chemistry,limits=fixture.synthetic_source(old,tmp_path)
    # The fixture creates 31 conservative births and 161 observations. Unlike
    # production, all short epochs are homogeneous, providing a known solution.
    runner=load(ROOT/'archive/study-runs/2026-11-03-post-pattern-division/run.py','post_ref_runner')
    previous=sys.modules.get('run');sys.modules['run']=runner
    try:reference=load(ROOT/'archive/study-runs/2026-11-03-post-pattern-division/reference.py','post_ref_driver')
    finally:
        if previous is None:sys.modules.pop('run')
        else:sys.modules['run']=previous
    from embryo.reference_streaming import reference_adapter
    job=dict(key='fixture_'+method,source='h1201_control_fine',event_count=31,observation_count=161,
        method=method,rtol=1e-12,atol=1e-14,max_step=.0046875)
    history=runner.R.read(source/job['source']/'history.json');ligand=np.array(history[0]['paths']['2']['amounts'])[0,2].sum()
    reports=[];result=reference.solve(job,source,dest,reference_adapter(runner.R,ligand,reports))
    assert result['passed'] and result['epochs']==32 and result['matched_records']==223
    assert len(reports)==32 and result['errors']['online']<1e-10 and result['errors']['budget']<1e-12
