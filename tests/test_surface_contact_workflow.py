"""The next constitutive screen has a fixed scope and honest failure states."""
import copy
import importlib.util
from pathlib import Path
import numpy as np
import pytest

REPO=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('surface_contact_workflow',REPO/'archive/study-runs/2026-11-08-surface-contact-tension/run.py')
workflow=importlib.util.module_from_spec(spec); spec.loader.exec_module(workflow)


def config(): return workflow.read(workflow.CONFIG)


def observation():
    return dict(energy=1.,projected_rate=0.,volume_error=.01,boundary_occupancy=1e-12,
        simplex_error=2e-16,minimum_phase=0.,separation_over_radius=1.,volumes=[1.,1.],
        cap=dict(resolved=True,angle_degrees=100.),time=30.,core_components=[1,1],
        core_fraction=[.2,.2],core_overlap=0.)


def test_panel_has_24_paths_and_physical_clocks():
    c=config(); jobs=workflow.jobs(c)
    assert len(jobs)==len({j['key'] for j in jobs})==24
    assert {j['settings']['free_gain'] for j in jobs}=={1,2,4}
    assert workflow.steps(c['end'],c['interval'])==100
    assert workflow.steps(c['late_window'],c['interval'])==10
    for j in jobs:
        assert workflow.steps(c['end'],j['dt']) in (32000,64000)


@pytest.mark.parametrize('change',[{'gains':[1,8]},{'spacings':[.014]}, {'clocks':{'coarse':.01}}])
def test_changed_panel_rejected(change):
    with pytest.raises(ValueError): workflow.jobs(dict(config(),**change))


def test_clock_and_finite_json_fail_closed(tmp_path):
    with pytest.raises(ValueError): workflow.steps(.31,.03)
    p=tmp_path/'bad.json'; p.write_text('{"rate":NaN}')
    with pytest.raises(ValueError): workflow.read(p)


@pytest.mark.parametrize('metric,value,gate',[
    ('volume_error',.06,'volume'),('boundary_occupancy',1e-6,'boundary'),
    ('simplex_error',1e-9,'simplex'),('minimum_phase',-1e-9,'nonnegative'),
    ('energy',1.01,'energy')])
def test_numerical_failures_are_not_physical_passes(metric,value,gate):
    first=observation(); second=dict(first,**{metric:value})
    assert not workflow.path_checks([first,second],config()['limits'])[gate]


def test_unresolved_angles_are_not_claimed_qualified():
    a=observation(); a['cap']=dict(resolved=False,angle_degrees=None)
    result=workflow.compare([a],[copy.deepcopy(a)],config()['limits'],'clock')
    assert result['passed'] and not result['angle_qualified']
    assert result['angle_difference_degrees'] is None
    assert not workflow.compare([a],[observation()],config()['limits'],'clock')['passed']


def test_rate_is_assessed_over_the_whole_late_window():
    early=dict(observation(),time=27.,projected_rate=.0002)
    result=workflow.physical([early,observation()],config())
    assert not result['stationary']
    assert result['intact_interiors']
    failed=observation(); failed['core_components']=[0,0]
    assert not workflow.physical([failed],config())['intact_interiors']


def test_pin_drift_rejected(tmp_path):
    p=tmp_path/'source'; p.write_text('old')
    protocol={'pins':{str(p):workflow.sha(p)}}
    workflow.verify(protocol); p.write_text('new')
    with pytest.raises(ValueError): workflow.verify(protocol)


def test_atomic_writer_rejects_nonfinite_and_partial_overwrite(tmp_path):
    p=tmp_path/'value.json'; workflow.write(p,{'x':2})
    with pytest.raises(ValueError): workflow.write(p,{'x':np.nan})
    assert workflow.read(p)=={'x':2}
    with pytest.raises(FileExistsError): workflow.write(p,{'x':3})
