"""Fixed-cohort execution, real spawn and endpoint qualification contracts."""
import importlib.util
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

ROOT=Path(__file__).resolve().parents[1]
STAGE=ROOT/'archive/study-runs/2026-11-05-daughter-context'


def load(path,name):
    spec=importlib.util.spec_from_file_location(name,path)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m


RUN=load(STAGE/'run.py','daughter_context_test_runner')
old=sys.modules.get('run');sys.modules['run']=RUN
try:AUDIT=load(STAGE/'audit.py','daughter_context_test_audit')
finally:
    if old is None:sys.modules.pop('run')
    else:sys.modules['run']=old


def test_inventory_covers_all_pairs_both_clocks_and_independent_formulation():
    groups={g:[dict(key=f'pair_{i:02d}',N=str(i),G=str(i+count)) for i in range(count)]
            for g,count in [('mothers32',16),('daughters64',32)]}
    inventory=RUN.jobs(groups)
    assert len(inventory)==520 and len({j['key'] for j in inventory})==520
    for group,pairs in groups.items():
        for pair in pairs:
            selected=[j for j in inventory if j['group']==group and j['pair']==pair]
            assert len(selected)==10 and {j['clock'] for j in selected}=={'fine','refined'}
            assert {j['variant'] for j in selected}==set(RUN.assay.VARIANTS)
    assert sum(j['mode']=='native' for j in inventory)==20
    assert sum(j['mode']=='sham' for j in inventory)==20


def test_spawned_worker_execution_and_source_mutation_rejection(tmp_path):
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',CUDA_VISIBLE_DEVICES='')
    result=subprocess.run([sys.executable,str(STAGE/'run.py'),'selftest','--root',str(tmp_path/'spawn')],
        env=env,cwd=ROOT,capture_output=True,text=True,timeout=120)
    assert result.returncode==0,result.stdout+result.stderr
    assert all(x in result.stdout for x in ('spawned_workers_passed','source_mutation_rejected','full_assessment_passed'))
    assert (tmp_path/'spawn/results/mutation.failure.json').exists()


def test_endpoint_classes_are_a_gate_even_with_small_continuous_error():
    a=dict(concentrations=np.ones((3,3,2)),metadata=dict(profiles={'0.2/0.8':[1,-1]}))
    b=dict(concentrations=np.ones((3,3,2))*(1+1e-7),metadata=dict(profiles={'0.2/0.8':[1,-1]}))
    assert AUDIT.numeric_comparison([a,b],1e-5)['qualified']
    b['metadata']['profiles']['0.2/0.8'][0]=0
    assert not AUDIT.numeric_comparison([a,b],1e-5)['qualified']


def test_effect_floor_and_uncertainty_cannot_be_replaced_by_sign():
    c=dict(effect_floor=.01,numerical_factor=5.)
    assert not AUDIT.bounds(.001,.001,0.,c)['resolved']
    assert not AUDIT.bounds(.1,-.1,0.,c)['resolved']
    assert not AUDIT.bounds(.1,.101,.03,c)['resolved']
    assert AUDIT.bounds(-1.,-1.001,1e-5,c)['resolved']


def test_export_rejects_unrecognized_checkpoint_backend(tmp_path):
    p=tmp_path/'diagnostic.npz';np.savez(p,numerical_backend='unqualified-diagnostic')
    with pytest.raises(ValueError,match='backend/provenance'):RUN.assay.export_checkpoint(p)
