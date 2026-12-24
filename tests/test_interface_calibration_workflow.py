import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest


REPO = Path(__file__).resolve().parents[1]
SOURCE = REPO/'archive/study-runs/2026-11-07-interface-calibration/run.py'
spec = importlib.util.spec_from_file_location('interface_workflow', SOURCE)
workflow = importlib.util.module_from_spec(spec)
spec.loader.exec_module(workflow)


def config():
    return json.loads((REPO/'docs/interface_calibration_config.json').read_text())


def test_panel_contains_width_clock_grid_and_domain_controls():
    jobs = workflow.jobs(config())
    assert len(jobs) == 20
    assert sum(j['panel']=='domain' for j in jobs) == 4
    grouped = {}
    for j in jobs:
        key = (j['radius'],j['width'],j['extent'],j['grid'])
        grouped.setdefault(key,[]).append(j['dt'])
    assert len(grouped) == 10
    assert all(sorted(v)==[.0009375,.001875] for v in grouped.values())
    assert sum(j['radius']==.4 for j in jobs)==4


def test_continuum_energy_and_interface_time_controls_are_constant():
    c = config()
    for j in workflow.jobs(c):
        s = workflow.specification(c,j)
        eps, gamma, mobility = s['interface_width'],s['surface_tension'],s['mobility']
        assert gamma*eps == pytest.approx(.085,rel=1e-14)
        assert mobility*eps == pytest.approx(.085,rel=1e-14)
        assert mobility*gamma*eps**2 == pytest.approx(.085**2,rel=1e-14)
        assert eps/(2*s['extent']/s['grid']) >= 2.25


def test_physical_rhs_drives_the_equilibrium_screen():
    base=dict(volumes=[1.],peak_phi=[1.],nearest_center_distance=[None],
        energy={'total':1.},components=[1],
        force_effective=dict(max_abs=8e-5),force_visible=dict(max_abs=8e-5),
        physical_rhs_effective=dict(max_abs=1.6e-4,interface_voxels=10),
        physical_rhs_visible=dict(max_abs=1.6e-4,interface_voxels=10))
    rows=[dict(base,time=t) for t in (0.,.075,.15,.225,.3)]
    result=workflow.stationarity(rows)
    assert result['late_observables_stable']
    assert not result['force_small'] and not result['candidate_equilibrium']
    assert result['maximum_force'] == 1.6e-4


def _short_spec(c, clock, dt):
    job=dict(key='thin_'+clock,kind='single',preparation='isolated',panel='main',
        radius=.2,width=.0425,extent=.56,grid=64,clock=clock,dt=dt,
        spec=f'specs/{clock}.json')
    value=workflow.specification(c,job)
    value.update(end=.00375,interval=.001875)
    return job,value


def test_real_worker_records_physical_and_update_clocks(tmp_path):
    c=config(); job,s=_short_spec(c,'coarse',.001875)
    (tmp_path/'specs').mkdir(); (tmp_path/'cases').mkdir()
    workflow.write(tmp_path/job['spec'],s)
    workflow.write(tmp_path/'protocol.json',dict(config=c,jobs=[job],pinned_sha256={}))
    result=workflow.worker(tmp_path,job['key'])
    assert result['passed']
    row=result['endpoint']
    assert row['time']==.00375
    assert row['physical_dt']==.001875 and row['mechanical_dt']==.00375
    assert row['physical_rhs_effective']['max_abs']==pytest.approx(
        2*row['force_effective']['max_abs'])
    assert row['physical_rhs_effective']['energy_decay_rate']==pytest.approx(
        2*row['force_effective']['discrete_directional_dissipation'])
    with np.load(tmp_path/'cases'/job['key']/'endpoint.npz') as z:
        metadata=json.loads(str(z['metadata']))
    assert metadata['physical_dt']==.001875 and metadata['config']['dt']==.00375
    assert metadata['mobility']==2


def test_real_paired_workers_pass_the_final_saved_audit(tmp_path):
    audit_spec=importlib.util.spec_from_file_location('interface_final_audit',SOURCE.with_name('assess.py'))
    audit=importlib.util.module_from_spec(audit_spec);audit_spec.loader.exec_module(audit)
    c=config(); (tmp_path/'specs').mkdir(); (tmp_path/'cases').mkdir()
    jobs=[]
    for clock,dt in c['clocks'].items():
        j,s=_short_spec(c,clock,dt);jobs.append(j);workflow.write(tmp_path/j['spec'],s)
    pins={str(tmp_path/j['spec']):workflow.sha(tmp_path/j['spec']) for j in jobs}
    workflow.write(tmp_path/'protocol.json',dict(config=c,jobs=jobs,pinned_sha256=pins))
    for j in jobs: workflow.worker(tmp_path,j['key'])
    result=audit.review(tmp_path)
    assert result['complete'] and result['passed'],result['errors']
    assert len(result['clock_pairs'])==1


def test_phase_carry_is_retained_and_no_existing_output_is_overwritten(tmp_path):
    c=config();job,s=_short_spec(c,'coarse',.001875)
    (tmp_path/'specs').mkdir();(tmp_path/'cases').mkdir()
    workflow.write(tmp_path/job['spec'],s)
    workflow.write(tmp_path/'protocol.json',dict(config=c,jobs=[job],pinned_sha256={}))
    workflow.worker(tmp_path,job['key'])
    with np.load(tmp_path/'cases'/job['key']/'initial.npz') as z:
        assert z['phi'].dtype==np.float32 and z['phase_carry'].dtype==np.float64
        assert np.any(z['phase_carry']!=0)
    with pytest.raises(FileExistsError):workflow.worker(tmp_path,job['key'])
