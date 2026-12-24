import copy
import importlib.util
from pathlib import Path
import numpy as np
import pytest


def runner():
    path=Path(__file__).resolve().parents[1]/'archive/study-runs/2026-11-08-moving-ternary-stable/run.py'
    spec=importlib.util.spec_from_file_location('moving_ternary_workflow',path)
    w=importlib.util.module_from_spec(spec);spec.loader.exec_module(w)
    return w


def fixture(seed=0):
    w=runner();c=w.read(w.CONFIG);target,angles=w.model.sharp_target();rows=[]
    for k in range(25):
        center=target+([.12,.08] if k==0 else np.array([.001,.001]))
        rows.append(dict(time=k*.25,center=center.tolist(),center_resolved=True,
                         distance_to_sharp=float(np.linalg.norm(center-target)),phase_rate=0.,
                         extra_phase_peak=seed*np.exp(-3*k*.25),extra_phase_integral=.1*seed*np.exp(-3*k*.25),
                         expected_angles=angles.tolist(),
                         tangents=[dict(resolved=True,angles=angles.tolist()) for _ in range(2)]+[dict(resolved=False)],
                         local=dict(applicable=seed==0,growth_resolved=True,minimum_slope_density=1.,maximum_growth_coefficient=-1.)))
    return w,c,rows


def test_panel_has_eight_paths_and_both_refinements():
    w=runner();jobs=w.jobs(w.read(w.CONFIG))
    assert len(jobs)==len({x['key'] for x in jobs})==8
    assert sum(a['seed']==b['seed'] and a['dx']==b['dx'] and a['dt']==2*b['dt'] for a in jobs for b in jobs)==4
    assert sum(a['seed']==b['seed'] and a['dt']==b['dt'] and 2*a['dx']==b['dx'] for a in jobs for b in jobs)==4
    with pytest.raises(ValueError):w.count(.25,.003)


def test_physical_gates_cover_required_bands_motion_and_stationarity():
    w,c,rows=fixture();assert w.physical(rows,c,0,0,.01)['passed']
    for field,value,gate in [('phase_rate',.002,'stationary'),('center',rows[0]['center'],'moved')]:
        changed=copy.deepcopy(rows);changed[-1][field]=value
        assert not w.physical(changed,c,0,0,.01)['gates'][gate]
    changed=copy.deepcopy(rows);changed[21]['tangents'][1]['resolved']=False
    assert not w.physical(changed,c,0,0,.01)['passed']
    assert w.physical(changed,c,0,0,.02)['passed']
    changed=copy.deepcopy(rows);changed[20]['tangents'][0]['angles'][0]+=6
    gates=w.physical(changed,c,0,0,.01)['gates']
    assert not gates['angles'] and not gates['tangent_bands']


def test_seeded_peak_and_integral_must_decay_not_merely_avoid_growth():
    w,c,rows=fixture(.001);assert w.physical(rows,c,.001,.001,.01)['passed']
    assert not w.physical(rows,c,.001,.0011,.01)['gates']['extra_phase']
    changed=copy.deepcopy(rows);changed[-1]['extra_phase_peak']=.0002
    assert not w.physical(changed,c,.001,.001,.01)['gates']['extra_phase']
    changed=copy.deepcopy(rows);changed[-1]['extra_phase_integral']=.00002
    assert not w.physical(changed,c,.001,.001,.01)['gates']['extra_phase']
    changed=copy.deepcopy(rows);changed[2]['extra_phase_integral']=.00011
    assert not w.physical(changed,c,.001,.001,.01)['gates']['extra_phase']


def test_local_negative_or_singular_directions_block_physical_pass():
    w,c,rows=fixture()
    for field,value,gate in [('minimum_slope_density',-.01,'local_energy'),
                             ('maximum_growth_coefficient',.01,'local_growth'),
                             ('growth_resolved',False,'local_growth')]:
        changed=copy.deepcopy(rows);changed[20]['local'][field]=value
        if field=='growth_resolved':changed[20]['local']['maximum_growth_coefficient']=None
        assert not w.physical(changed,c,0,0,.01)['gates'][gate]


def test_independent_precision_probe_on_mixed_state():
    w=runner();c=w.read(w.CONFIG)
    rng=np.random.default_rng(282);u=np.zeros((4,7,8));u[:3]=rng.uniform(.2,.9,(3,7,8));u[:3]/=u[:3].sum(0)
    result=w.precision_probe(u,dict(dx=.02),c,dict(local=dict(worst_index=[3,4])))
    assert result['passed'] and len(result['probes'])==7
    assert result['expected_slope']>0
