from types import SimpleNamespace
import numpy as np
import pytest
import torch
from embryo import development_response_timing as timing

def test_frames_keep_later_selected_ids_and_shared_dose():
    h=[dict(time=18.,ids=[24,23],chemistry=[[2.,3.],[4.,5.]],volumes=[1.,2.]),dict(time=78.,ids=[23,24],chemistry=[[.1,4.],[.2,5.]],volumes=[2.,1.])]
    for t in [18.,78.]:
        frame,idx=timing.source_frame(h,t,dict(low=23,high=24),.005)
        assert frame['ids'][idx['low']]==23
    with pytest.raises(ValueError,match='safety'):timing.source_frame(h,78.,dict(low=23,high=24),.1)
    with pytest.raises(ValueError,match='time'):timing.source_frame(h,42.,dict(low=23,high=24),.005)

@pytest.mark.parametrize('origin',[18.,78.])
@pytest.mark.parametrize('dt',[.001875,.0009375])
def test_start_uses_challenge_clock_and_preserves_untargeted_state(monkeypatch,origin,dt):
    cfg=SimpleNamespace(dt=.001875,validate=lambda:None)
    sim=SimpleNamespace(time=origin,config=cfg,ids=list(range(16)),host=SimpleNamespace(divisions=[]),device='cpu',activator=torch.zeros(16,dtype=torch.float64),inhibitor=torch.zeros(16,dtype=torch.float64),chemical_correction=torch.zeros((2,16),dtype=torch.float64))
    monkeypatch.setattr(timing,'digest',lambda p:'hash')
    monkeypatch.setattr(timing,'SinglePassOptimizedGpu',SimpleNamespace(from_baseline=lambda p:sim))
    j=dict(source='unused',source_sha256='hash',origin=origin,dt=dt,cell_id=7,initial=np.ones((2,16)).tolist(),initial_correction=np.zeros((2,16)).tolist())
    assert timing.start(j) is sim
    assert sim.step_number==round(origin/dt)==sim.host.step_number
    assert cfg.steps==round((origin+24)/dt) and cfg.save_every==round(.15/dt)
    assert sim.withdrawal==dict(cell_id=7,origin=origin,duration=0.,final_scale=1.)
    assert torch.equal(sim.activator,torch.ones(16,dtype=torch.float64))

def test_adapter_keeps_original_runner_unchanged():
    source=timing.adapted_source()
    assert 'sim.time-258.' not in source
    assert "sim.time-j['origin']" in source
    assert 'len(history)!=161' in source
    assert timing.run_stage.__globals__['run_path'] is timing.run_path
