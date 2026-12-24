import copy,importlib.util
from pathlib import Path
import numpy as np
import pytest


def runner():
    p=Path(__file__).resolve().parents[1]/'archive/study-runs/2026-11-08-moving-junction/run.py'
    spec=importlib.util.spec_from_file_location('moving_junction_workflow',p);w=importlib.util.module_from_spec(spec);spec.loader.exec_module(w);return w


def fixture():
    w=runner();c=w.read(w.CONFIG);target,angles=w.model.sharp_target();rows=[]
    for k in range(25):
        initial=k==0;center=target+([.12,.08] if initial else np.array([.001,.001]))
        rows.append(dict(time=k*.25,center=center.tolist(),center_resolved=True,distance_to_sharp=float(np.linalg.norm(center-target)),phase_rate=0.,extra_phase_peak=0.,expected_angles=angles.tolist(),rings=[dict(resolved=True,angles=angles.tolist()) for _ in range(2)]))
    return w,c,rows


def test_registered_panel_has_eight_paths_and_four_pairs_of_each_kind():
    w=runner();jobs=w.jobs(w.read(w.CONFIG));assert len(jobs)==len({x['key'] for x in jobs})==8
    assert sum(a['seed']==b['seed'] and a['dx']==b['dx'] and a['dt']==2*b['dt'] for a in jobs for b in jobs)==4
    assert sum(a['seed']==b['seed'] and a['dt']==b['dt'] and 2*a['dx']==b['dx'] for a in jobs for b in jobs)==4
    with pytest.raises(ValueError):w.count(.25,.003)


def test_physical_gates_detect_motion_stationarity_resolution_and_seed_growth():
    w,c,rows=fixture();assert w.physical(rows,c,0.,0.)['passed']
    changed=copy.deepcopy(rows);changed[20]['phase_rate']=.002
    assert not w.physical(changed,c,0.,0.)['gates']['stationary']
    changed=copy.deepcopy(rows);changed[-1]['center']=changed[0]['center']
    assert not w.physical(changed,c,0.,0.)['gates']['moved']
    changed=copy.deepcopy(rows);changed[21]['rings'][0]['resolved']=False;changed[21]['rings'][0]['angles']=None
    assert not w.physical(changed,c,0.,0.)['passed']
    assert not w.physical(rows,c,.001,.0011)['gates']['extra_phase']
    assert not w.physical(rows,c,0.,1e-10)['gates']['extra_phase']


def test_off_target_angle_and_radial_disagreement_are_not_hidden():
    w,c,rows=fixture();rows[22]['rings'][0]['angles'][0]+=6
    a=w.physical(rows,c,0.,0.)
    assert not a['gates']['angles'] and not a['gates']['radial']
