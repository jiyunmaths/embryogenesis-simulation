"""Checks for isolated speed candidates; production methods stay untouched."""
import importlib.util
from pathlib import Path
import numpy as np
import pytest
import torch
from embryo.development_gpu import project_phase, occupancy64

PATH=Path(__file__).parents[1]/'archive/benchmarks/2026-11-06-development-speed/candidate.py'
spec=importlib.util.spec_from_file_location('development_speed_candidate_test',PATH)
candidate=importlib.util.module_from_spec(spec);spec.loader.exec_module(candidate)
gpu=pytest.mark.skipif(not torch.cuda.is_available(),reason='Actual CUDA device required')

@gpu
@pytest.mark.parametrize('n',[1,2,16,32,64])
@pytest.mark.parametrize('beta',[0.,.35,.95])
def test_rank2_matches_direct_nonconstant_adhesion(n,beta):
    generator=torch.Generator(device='cuda').manual_seed(20261106+n)
    fields=torch.rand((n,2051),dtype=torch.float64,device='cuda',generator=generator)**8
    fields[:,0]=0.;fields[:,1]=0.;fields[0,1]=.3
    r=torch.tanh(3*torch.randn(n,dtype=torch.float64,device='cuda',generator=generator))
    direct=1.2*(1+beta*r[:,None]*r[None,:]);direct.fill_diagonal_(0.)
    actual=candidate.rank2_adhesion(fields,r,1.2,beta)
    torch.testing.assert_close(actual,direct@fields,atol=1e-13,rtol=2e-14)

@gpu
@pytest.mark.parametrize('targets_scale',[[1.,1.,1.],[.98,1.02,1.001]])
def test_batched_projection_matches_serial_and_preserves_other_cells(targets_scale):
    generator=torch.Generator(device='cuda').manual_seed(729)
    fields=(.01+.98*torch.rand((4,12,12,12),device='cuda',generator=generator)).float()
    carry=(torch.rand(fields.shape,dtype=torch.float64,device='cuda',generator=generator)-.5)*1e-9
    old,old_carry=fields.clone(),carry.clone();indices=[0,2,3];dx=.02
    targets=[float(occupancy64(fields[i].double()+carry[i]).sum()*dx**3)*scale for i,scale in zip(indices,targets_scale)]
    expected,corrections=fields.clone(),carry.clone()
    for i,target in zip(indices,targets):
        p,e,_=project_phase(expected[i],corrections[i],target,dx)
        expected[i].copy_(p);corrections[i].copy_(e)
    candidate.batched_projection(fields,carry,indices,targets,dx)
    torch.testing.assert_close(fields.double()+carry,expected.double()+corrections,atol=3e-12,rtol=0)
    assert torch.equal(fields[1],old[1]) and torch.equal(carry[1],old_carry[1])
    for i,target in zip(indices,targets):
        assert abs(float(occupancy64(fields[i].double()+carry[i]).sum()*dx**3)/target-1)<=1.01e-7

def test_empty_projection_and_invalid_rank2_input():
    assert candidate.batched_projection(None,None,[],[],.1)==0.
    with pytest.raises(ValueError):candidate.rank2_adhesion(torch.ones(2,4),torch.ones(2),1.,.3)

def test_candidate_has_separate_checkpoint_identity():
    from embryo.proliferation_memory_gpu import MemoryProliferationGpu
    assert candidate.Candidate.numerical_backend!=MemoryProliferationGpu.numerical_backend
    assert candidate.Candidate.step is not MemoryProliferationGpu.step
