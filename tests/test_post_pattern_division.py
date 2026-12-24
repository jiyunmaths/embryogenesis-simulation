"""Scope, selection, delayed readouts and unchanged numerical equations."""
import ast
from copy import deepcopy
import importlib.util
import inspect
import os
from pathlib import Path
import textwrap
import numpy as np
import pytest
import torch
from embryo.post_pattern_assays import select_mothers,retention,no_division_comparison
from embryo.post_pattern_gpu import PostPatternGpu,spatial_force,validate_host
from embryo.fresh_regulatory_gpu import FreshRegulatoryGpu,spatial_force as old_force

HERE=Path(__file__).resolve().parents[1]/'archive/study-runs/2026-11-03-post-pattern-division'
spec=importlib.util.spec_from_file_location('post_pattern_runner_test',HERE/'run.py')
C=importlib.util.module_from_spec(spec);spec.loader.exec_module(C)


def tree(fn):return ast.dump(ast.parse(textwrap.dedent(inspect.getsource(fn))))


def test_step_and_force_formulas_are_unchanged():
    assert tree(PostPatternGpu.step)==tree(FreshRegulatoryGpu.step)
    before=inspect.getsource(old_force).replace('1 <= count <= 32','32 <= count <= 34')
    assert before==inspect.getsource(spatial_force)


def test_four_paths_sixteen_references_and_only_count_capacity_changes():
    jobs,refs=C.inventory();source=C.R.read(C.SOURCE/'protocol.json')['jobs']
    assert len(jobs)==4 and len(refs)==16 and len({x['key'] for x in refs})==16
    for j in jobs:
        old=next(x for x in source if x['clock']==j['clock'])
        assert j['mechanical_config']==dict(old['mechanical_config'],max_cells=34)
        assert j['event_count']==31+(2 if j['branch']=='division' else 0)
        assert j['observation_count']==201
    assert {(r['method'],r['rtol'],r['atol'],r['max_step']) for r in refs}=={(m,t,t/100,.0046875) for m in ('Radau','BDF') for t in (1e-12,1e-13)}


def stable_history():
    addresses=[format(i,'05b') for i in range(32)]
    return [dict(time=float(t),ids=list(range(32)),addresses=addresses,
        profiles={k:[1]*16+[-1]*16 for k in ('.3/.7','.25/.75','.35/.65')}) for t in np.linspace(23.1,24,7)]


def test_selection_requires_common_stable_profiles_at_all_thresholds():
    a=stable_history();b=deepcopy(a)
    assert select_mothers(dict(fine=a,refined=b))==[dict(address='00000',source_label=1),dict(address='10000',source_label=-1)]
    b[0]['profiles']['.3/.7'][0]=0
    assert select_mothers(dict(fine=a,refined=b))[0]['address']=='00001'
    for row in b:
        for labels in row['profiles'].values():labels[:16]=[0]*16
    with pytest.raises(ValueError,match='No common stable mother'):select_mothers(dict(fine=a,refined=b))


def test_delayed_readout_is_not_birth_copy_and_matches_control():
    c=dict(eta=.1,alpha=10.,K=.9,tau_g=.1,tau_f=.1)
    high=np.array([10.,.01,.1]);low=np.array([.01,1.,.1]);before=np.stack([high,low],axis=1)
    after=np.stack([low,high,high],axis=1);vb=np.ones(2);va=np.array([1.,.5,.5])
    def row(t,ids,addresses,y):
        return dict(time=t,ids=ids,addresses=addresses,profiles={'.3/.7':[-1 if i==1 else 1 for i in ids]},paths={'2':dict(concentrations=[y.tolist()])})
    h=[row(24.,[0,1],['00000','10000'],before),row(25.5,[1,2,3],['10000','000000','000001'],after),row(27.5,[1,2,3],['10000','000000','000001'],after)]
    event=dict(time=24.5,parent=0,ids_before=[0,1],ids_after=[1,2,3],volumes_before=vb.tolist(),volumes_after=va.tolist(),
        paths={'2':dict(before=[(before*np.array([vb,vb,c['eta']*vb])).tolist()],after=[(after*np.array([va,va,c['eta']*va])).tolist()])})
    records=retention(h,[event],c,[dict(address='00000',source_label=1)])
    assert len(records)==4 and all(r['retained']=={'.3/.7':True} for r in records)
    assert {r['observed_time'] for r in records}=={25.5,27.5}
    control=[row(t,[0,1],['00000','10000'],before) for t in (25.5,27.5)]
    assert all(r['child_vs_no_division_log']==[0.,0.,0.] for r in no_division_comparison(records,control))
    censored=retention(h[:-1],[event],c,[dict(address='00000',source_label=1)])
    assert [r['exclusion'] for r in censored].count('window_ended')==2


def test_old_or_partial_checkpoint_is_rejected(tmp_path):
    p=tmp_path/'old.npz';np.savez(p,numerical_backend=FreshRegulatoryGpu.numerical_backend)
    with pytest.raises(ValueError,match='checkpoint required'):PostPatternGpu.restore(p)


@pytest.mark.skipif(os.environ.get('EMBRYO_CUDA_TESTS')!='1',reason='Explicit GPU opt-in')
@pytest.mark.parametrize('count',[32,33,34])
def test_force_at_each_new_count_against_original(count):
    from embryo.gpu_precision_control import force
    gen=torch.Generator(device='cuda').manual_seed(1203901);n=12;shape=(count,n,n,n);dev='cuda:0'
    p=torch.rand(shape,generator=gen,device=dev)
    tensors=[p,torch.rand(shape,generator=gen,device=dev),torch.rand(shape,dtype=torch.float64,generator=gen,device=dev),
        torch.rand((count,3),dtype=torch.float64,generator=gen,device=dev),.2*torch.rand((count,3),dtype=torch.float64,generator=gen,device=dev),
        torch.ones(count,dtype=torch.float64,device=dev),torch.zeros(count,dtype=torch.float64,device=dev),
        torch.empty(shape,dtype=torch.float64,device=dev),torch.empty_like(p),torch.zeros(2,dtype=torch.int32,device=dev),
        torch.full(shape,1e-10,dtype=torch.float64,device=dev),torch.zeros(2,dtype=torch.int32,device=dev)]
    other=[x.clone() for x in tensors];args=(count,n,1,.1,.6,.085,.35,3.,.0001)
    spatial_force(tensors,args);force(other,args)
    assert float(abs(tensors[8].double()+tensors[10]-other[8].double()-other[10]).max())<1e-12
    assert torch.equal(tensors[9],other[9])
    with pytest.raises(ValueError):old_force(tensors,args) if count>32 else spatial_force(tensors,(31,*args[1:]))
