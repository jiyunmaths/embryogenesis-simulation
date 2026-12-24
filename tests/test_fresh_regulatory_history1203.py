"""New history dispatch must preserve the qualified science and matched inputs."""
from copy import deepcopy
import importlib.util
import json
import os
from pathlib import Path
import sys

import numpy as np
import pytest

HERE = Path(__file__).resolve().parents[1]/'archive/study-runs/2026-11-02-fresh-regulatory-1203'
spec = importlib.util.spec_from_file_location('history1203_runner_test', HERE/'run.py')
C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)


def load(name):
    spec = importlib.util.spec_from_file_location('history1203_'+name, HERE/(name+'.py'))
    module = importlib.util.module_from_spec(spec)
    previous = sys.modules.get('run'); sys.modules['run'] = C
    try: spec.loader.exec_module(module)
    finally:
        if previous is None: sys.modules.pop('run')
        else: sys.modules['run'] = previous
    return module


def test_only_seed_changes_in_the_eight_new_mechanical_configurations():
    original = C.R.read(C.C.BASE/'protocol.json'); saved = deepcopy(original)
    jobs, refs = C.inventory(original)
    assert original == saved and len(jobs) == 8 and len(refs) == 32
    assert {(j['branch'],j['clock']) for j in jobs} == {
        (b,c) for b in C.BRANCHES for c in ('fine','refined')}
    for j in jobs:
        old = next(x for x in original['jobs'] if x['clock']==j['clock'])
        assert j['history'] == j['mechanical_config']['seed'] == 1203
        expected = dict(old['mechanical_config'], seed=1203)
        assert j['mechanical_config'] == expected
        assert j['key'] == f'h1203_{j["branch"]}_{j["clock"]}'
    assert len({r['key'] for r in refs}) == 32
    assert {(r['method'],r['rtol'],r['atol'],r['max_step']) for r in refs} == {
        (m,t,t/100,.0046875) for m in ('Radau','BDF') for t in (1e-12,1e-13)}
    with pytest.raises(ValueError): C.inventory(original,1202)


def test_auditor_changes_only_history_and_baseline_lookup():
    source = (C.OLD/'review.py').read_text()
    substitutions = {
        'from run import R, ROOT, BASE, initial_state':'from run import R, ROOT, BASE, HISTORY, initial_state',
        "f'h1201_control_{job[\"clock\"]}'":"f'h{HISTORY}_control_{job[\"clock\"]}'",
        "f'h1201_control_{clock}'":"f'h{HISTORY}_control_{clock}'",
        'independent_histories=[1201]':'independent_histories=[HISTORY]'}
    for before, after in substitutions.items():
        assert source.count(before)==1; source=source.replace(before,after)
    assert source == (HERE/'audit.py').read_text()


def test_lossless_json_preserves_failed_scientific_gates():
    a = load('review')
    record={'passed':np.bool_(False),'value':np.float64(.0397),'n':np.int64(32)}
    assert json.loads(json.dumps(a.json_value(record),allow_nan=False)) == {
        'passed':False,'value':.0397,'n':32}
    with pytest.raises(ValueError): json.dumps(a.json_value({'x':np.float64(np.nan)}),allow_nan=False)
    with pytest.raises(TypeError): json.dumps(a.json_value({'x':object()}),allow_nan=False)


def test_full_saved_clock_comparison_retains_cell_specific_failure():
    a = load('review').A
    p=C.R.read(C.PRIOR/'polarity/protocol.json')
    h=[C.R.read(C.PRIOR/'polarity'/f'h1202_polarity_{clock}/history.json') for clock in ('fine','refined')]
    observed=a.clock_pair(*h,p['config']['limits'])
    expected=C.R.read(C.PRIOR/'polarity/review.json')['timestep_pair']
    for key,value in observed.items():assert value==expected[key]
    assert observed['passed'] and not observed['cell_specific_claims_qualified']
    h[1][-1]['axis_ratio'] *= 1.1
    assert not a.clock_pair(*h,p['config']['limits'])['passed']


@pytest.mark.skipif(os.environ.get('EMBRYO_CUDA_TESTS')!='1',reason='Explicit GPU opt-in')
def test_actual_grid120_starts_share_inputs_within_history_but_not_between_histories():
    import gc
    import torch
    from embryo.fresh_regulatory_gpu import FreshRegulatoryGpu
    from embryo.fresh_regulatory_assays import initial_signature
    from embryo.model import Config
    torch.set_num_threads(1)
    original=C.R.read(C.C.BASE/'protocol.json');jobs,_=C.inventory(original)
    normalized=None
    for j in jobs:
        sim=FreshRegulatoryGpu.fresh(Config(**j['mechanical_config']), original['config']['chemistry'],
            original['config']['branches'][j['branch']])
        signature=json.loads(json.dumps(initial_signature(sim)))
        current=C.initial_state(signature)
        if normalized is None:normalized=current
        else:assert current==normalized
        assert current['fresh_spec']['seed']==1203
        for history,base in [(1201,C.C.BASE),(1202,C.PRIOR/'control')]:
            old=C.R.read(base/f'h{history}_control_{j["clock"]}/initial-signature.json')
            assert current['random_states'] != old['random_states']
            assert current['arrays']['due']['sha256'] != old['arrays']['due']['sha256']
        for key in ('cg','ca','chi'):
            assert signature['feedback_spec'][key]==original['config']['branches'][j['branch']][key]
        del sim;gc.collect();torch.cuda.empty_cache()
