"""Whole-generation scheduling and preservation of accepted physical methods."""
import importlib.util
import inspect
import os
from pathlib import Path

import numpy as np
import pytest

from embryo.post_pattern_gpu import PostPatternGpu,spatial_force as old_force
from embryo.proliferation_gpu import ProliferationGpu,spatial_force,validate_schedule
from embryo.proliferation_assays import schedule,whole_generation_overlap

ROOT=Path(__file__).resolve().parents[1]
HERE=ROOT/'archive/study-runs/2026-11-04-whole-generation'
spec=importlib.util.spec_from_file_location('whole_generation_tests',HERE/'run.py')
C=importlib.util.module_from_spec(spec);spec.loader.exec_module(C)


def test_equations_and_complete_checkpoint_schema_are_unchanged():
    assert inspect.getsource(ProliferationGpu.step)==inspect.getsource(PostPatternGpu.step)
    assert inspect.getsource(ProliferationGpu._complete_division)==inspect.getsource(PostPatternGpu._complete_division)
    assert inspect.getsource(spatial_force)==inspect.getsource(old_force).replace('32 <= count <= 34','32 <= count <= 64')
    for name in ('checkpoint','restore'):
        assert inspect.getsource(getattr(ProliferationGpu,name))==inspect.getsource(getattr(PostPatternGpu,name)).replace('post_pattern_spec','proliferation_spec')
    old=HERE.with_name('2026-11-03-formation-division-1202')
    for name in ('audit.py','reference.py','worker.py'):assert (HERE/name).read_bytes()==(old/name).read_bytes()


def test_all_mothers_scheduled_once_without_reading_fates_or_geometry():
    addresses=[format(i,'05b') for i in range(32)]
    a=schedule(addresses);assert a==schedule(addresses[::-1])
    np.testing.assert_allclose(sorted(a.values()),16.5+.1*np.arange(32),rtol=0,atol=1e-14)
    assert list(a.values())!=sorted(a.values())
    validate_schedule(addresses,16.2,a)
    bad=dict(a);bad[addresses[1]]=bad[addresses[0]]
    with pytest.raises(ValueError):validate_schedule(addresses,16.2,bad)
    with pytest.raises(ValueError):validate_schedule(addresses[:-1],16.2,a)
    with pytest.raises(ValueError):schedule(addresses[:-1])


def test_inventory_has_full_generation_and_unchanged_clocks_references():
    jobs,refs=C.inventory();assert len(jobs)==4 and len(refs)==16
    old=C.R.read(C.SOURCE/'protocol.json')['jobs']
    for j in jobs:
        source=next(v for v in old if v['clock']==j['clock'])
        assert j['mechanical_config']==dict(source['mechanical_config'],max_cells=64)
        assert j['event_count']==(63 if j['branch']=='division' else 31)
        assert j['final_cells']==(64 if j['branch']=='division' else 32)
        assert j['observation_count']==161
    assert {(r['method'],r['rtol'],r['atol'],r['max_step']) for r in refs}=={
        (m,t,t/100,.0046875) for m in ('Radau','BDF') for t in (1e-12,1e-13)}


def test_other_checkpoint_backend_is_rejected(tmp_path):
    p=tmp_path/'old.npz';np.savez(p,numerical_backend=PostPatternGpu.numerical_backend)
    with pytest.raises(ValueError,match='checkpoint required'):ProliferationGpu.restore(p)


def test_whole_generation_completion_does_not_imply_formation_overlap():
    history=[]
    for i in range(53):
        t=16.2+.15*i
        history.append(dict(time=t,ids=list(range(64)),dividing_ids=[0] if 16.8<t<20.1 else [],
            profiles={k:([1,-1]*32 if t>=17.5 else [0]*64) for k in ('0.15/0.85','0.2/0.8','0.25/0.75')}))
    events=[dict(time=17.+.1*i,parent_address=format(i,'05b')) for i in range(32)]
    yes=whole_generation_overlap(history,events)
    assert yes['primary_overlap_demonstrated'] and yes['whole_generation_completed']
    for row in history:row['dividing_ids']=[]
    no=whole_generation_overlap(history,events)
    assert no['whole_generation_completed'] and not no['primary_overlap_demonstrated']
    assert not whole_generation_overlap(history,events[:2])['whole_generation_completed']


@pytest.mark.skipif(os.environ.get('EMBRYO_CUDA_TESTS')!='1',reason='Explicit GPU opt-in')
@pytest.mark.parametrize('count',range(32,65))
def test_force_against_original_at_every_new_count(count):
    import torch
    from embryo.gpu_precision_control import force
    gen=torch.Generator(device='cuda').manual_seed(1203064+count)
    n=12;shape=(count,n,n,n);dev='cuda:0';p=torch.rand(shape,generator=gen,device=dev)
    tensors=[p,torch.rand(shape,generator=gen,device=dev),torch.rand(shape,dtype=torch.float64,generator=gen,device=dev),
        torch.rand((count,3),dtype=torch.float64,generator=gen,device=dev),.2*torch.rand((count,3),dtype=torch.float64,generator=gen,device=dev),
        torch.ones(count,dtype=torch.float64,device=dev),torch.zeros(count,dtype=torch.float64,device=dev),
        torch.empty(shape,dtype=torch.float64,device=dev),torch.empty_like(p),torch.zeros(2,dtype=torch.int32,device=dev),
        torch.full(shape,1e-10,dtype=torch.float64,device=dev),torch.zeros(2,dtype=torch.int32,device=dev)]
    other=[x.clone() for x in tensors];args=(count,n,1,.1,.6,.085,.35,3.,.0001)
    spatial_force(tensors,args);force(other,args)
    assert float(abs(tensors[8].double()+tensors[10]-other[8].double()-other[10]).max())<1e-12
    assert torch.equal(tensors[9],other[9])
