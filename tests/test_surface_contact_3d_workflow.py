"""Panel, failure gates and complete report/checkpoint path before production."""
import importlib.util
import json
from pathlib import Path
from dataclasses import asdict
import numpy as np
import pytest
from embryo.surface_contact_screen import Settings

REPO=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('surface_3d_workflow',REPO/'archive/study-runs/2026-11-08-surface-contact-3d/run.py')
w=importlib.util.module_from_spec(spec);spec.loader.exec_module(w)


def config():return w.read(w.CONFIG)


def observation():
    return dict(time=30.,volume_error=0.,boundary_occupancy=0.,simplex_error=0.,minimum_phase=0.,
        energy=1.,projected_rate=0.,volumes=[1.,1.],separation_over_radius=1.,
        ellipticity=[0.,0.],core_components=[1,1],core_fraction=[.2,.2],core_overlap=0.,
        cap=dict(resolved=True,angle_degrees=100.,angle_spread=0.))


def test_panel_has_eight_unique_paths_four_clock_pairs_and_fixed_horizon():
    c=config();jobs=w.jobs(c)
    assert len(jobs)==len({j['key'] for j in jobs})==8
    assert c['end']==30 and c['late_window']==3
    assert {j['source_key'] for j in jobs}=={f'f{g}_cap_dx0.014_{clock}' for g in [1,2] for clock in ['coarse','fine']}
    assert sum(w.steps(c['end'],j['dt']) for j in jobs)==384000


@pytest.mark.parametrize('change',[{'gains':[1,4]},{'stretches':[1]},{'dx':.0105}])
def test_scope_cannot_silently_change(change):
    with pytest.raises(ValueError):w.jobs(dict(config(),**change))


def test_native_json_handles_all_gate_types_without_empty_failure_files(tmp_path):
    obs=observation();gates=w.checks([obs,dict(obs,energy=.9)],config()['limits'])
    p=tmp_path/'record.json'
    w.write(p,dict(checks=gates,flag=np.bool_(False),values=np.array([1.,2.])))
    assert w.read(p)['flag'] is False
    with pytest.raises(ValueError):w.write(tmp_path/'nonfinite.json',{'x':np.nan})
    assert not (tmp_path/'nonfinite.json.tmp').exists()
    with pytest.raises(FileExistsError):w.write(p,{'new':1})


@pytest.mark.parametrize('metric,value,gate',[('volume_error',.1,'volume'),('boundary_occupancy',.1,'boundary'),
    ('simplex_error',.1,'simplex'),('minimum_phase',-.1,'nonnegative'),('energy',1.1,'energy')])
def test_failures_remain_false_after_serialization(metric,value,gate):
    a=observation();b=dict(a,**{metric:value})
    gates=w.native(w.checks([a,b],config()['limits']))
    assert json.loads(json.dumps(gates))[gate] is False


def test_unresolved_angle_is_not_value_agreement():
    a=observation();a['cap'].update(resolved=False,angle_degrees=None)
    result=w.compare([a],[a],config()['limits'],'paired')
    assert result['passed'] and not result['angle_qualified']
    assert not w.compare([a],[observation()],config()['limits'],'paired')['passed']


def test_return_requires_resolved_perturbation_and_entire_late_window():
    c=config();initial=dict(observation(),time=0.,ellipticity=[.15,.15])
    end=dict(observation(),ellipticity=[.001,.001])
    result=w.physical([initial,end],c,1.08)
    assert result['challenge_resolved'] and result['ellipticity_return']
    early=dict(end,time=27.,ellipticity=[.03,.03],projected_rate=.002)
    result=w.physical([initial,early,end],c,1.08)
    assert not result['ellipticity_return'] and not result['stationary']
    small=dict(initial,ellipticity=[.001,.001])
    assert not w.physical([small,end],c,1.08)['challenge_resolved']


def test_complete_worker_serialization_and_saved_endpoint_reference(tmp_path,monkeypatch):
    class CpuFixture:
        def __init__(self,p,c):self.p=p.copy();self.c=c
        def advance(self,n,dt):
            for _ in range(n):self.p=w.model.step(self.p,self.c,dt)
        def host(self):return self.p.copy()
    monkeypatch.setattr(w.model,'GpuDoublet',CpuFixture)
    c=config();c.update(end=.0002,interval=.0001,late_window=.0001,cpu_gpu_steps=2)
    # Tiny algebra fixture is deliberately not a physical resolution experiment.
    c['limits'].update(boundary=1.,volume=1.)
    s=Settings(dx=.042,radial_extent=.126,axial_half_extent=.168,radius=.06,epsilon=.014)
    job=dict(key='fixture',settings=asdict(s),stretch=1.,dt=.0001)
    (tmp_path/'cases').mkdir();w.write(tmp_path/'protocol.json',{'pins':{}})
    result=w.worker(tmp_path,job,c)
    assert result['complete'] and result['numerical_passed']
    assert w.read(tmp_path/'cases/fixture/result.json')==w.native(result)
    assert result['endpoint_reference']['field_error']==0
    history=w.read(tmp_path/'cases/fixture/history.json')
    with np.load(tmp_path/'cases/fixture/late_fields.npz') as data:
        assert set(data.files)=={'p0001','p0002'}
        for k in [1,2]:assert w.model.observe(data[f'p{k:04d}'],s,k*.0001)==history[k]


def test_source_pin_drift_fails(tmp_path):
    p=tmp_path/'pin';p.write_text('original');protocol={'pins':{str(p):w.sha(p)}}
    w.verify(protocol);p.write_text('changed')
    with pytest.raises(ValueError):w.verify(protocol)
