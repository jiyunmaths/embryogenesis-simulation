import importlib.util
import json
from pathlib import Path

import pytest


HERE = Path(__file__).resolve().parents[1]
SOURCE = HERE/'archive/study-runs/2026-11-07-mechanical-calibration/run.py'
spec = importlib.util.spec_from_file_location('mechanical_calibration_workflow', SOURCE)
workflow = importlib.util.module_from_spec(spec)
spec.loader.exec_module(workflow)


def config():
    return json.loads((HERE/'docs/mechanical_calibration_config.json').read_text())


def test_registered_panel_has_matched_physical_and_clock_controls():
    values = workflow.jobs(config())
    assert len(values) == 24
    physical = {}
    for value in values:
        key = (value['kind'], value['preparation'], value['radius'], value['grid'])
        physical.setdefault(key, []).append(value['dt'])
    assert len(physical) == 12
    assert all(sorted(v) == [.0009375, .001875] for v in physical.values())
    assert sum(v['grid'] == 160 for v in values) == 8
    assert all(v['radius'] == .2 for v in values if v['grid'] == 160)


def test_every_spec_keeps_fixed_mechanics_and_prespecified_overlap():
    c = config()
    for value in workflow.jobs(c):
        s = workflow.specification(c, value)
        assert s['interface_width'] == .085
        assert s['surface_tension'] == 1 and s['adhesion'] == 4
        assert s['repulsion'] == 3 and s['volume_stiffness'] == 12
        if s['preparation'] == 'overlap':
            assert s['overlap_fraction'] == .25
        else:
            assert 'overlap_fraction' not in s
        assert s['end'] == 1.5
    assert c['chemistry_policy'] == 'full_ligand_dynamics_for_scientific_assays'


def test_initialization_gate_checks_actual_gap_separately_from_volume():
    row = dict(max_volume_error=0., volumes=[1.,1.], components=[1,1],
               axial_contour_geometry={'gap':.02})
    spec = dict(kind='doublet', preparation='tangent', radius=.2)
    gates = workflow.initial_checks(row, spec, config()['limits'])
    assert gates['volume'] and not gates['supplied_contact_gap']
    row['axial_contour_geometry']['gap'] = 0.
    assert all(workflow.initial_checks(row, spec, config()['limits']).values())


def test_protocol_mutation_is_detected(tmp_path):
    f = tmp_path/'input.txt'
    f.write_text('original')
    p = {'pinned_sha256':{str(f):workflow.sha(f)}}
    workflow.verify(p)
    f.write_text('changed')
    with pytest.raises(ValueError, match='input changed'):
        workflow.verify(p)


def test_worker_saves_actual_passive_path_with_phase_carry(tmp_path):
    c = config()
    job = dict(key='short', kind='single', preparation='isolated', radius=.3,
               grid=32, clock='coarse', dt=.001875, spec='specs/short.json')
    s = workflow.specification(c, job)
    s.update(extent=1.12, end=.00375, interval=.001875)
    (tmp_path/'specs').mkdir()
    (tmp_path/'cases').mkdir()
    workflow.write(tmp_path/job['spec'], s)
    workflow.write(tmp_path/'protocol.json', dict(config=c, jobs=[job], pinned_sha256={}))
    r = workflow.worker(tmp_path, 'short')
    assert r['complete'] and r['passed']
    assert r['endpoint']['nearest_center_distance'] == [None]
    assert not r['stationarity']['equilibrium_established']
    assert set(r['saved_sha256']) == {'setup.json','history.json','initial.npz','endpoint.npz'}
    with pytest.raises(FileExistsError):
        workflow.worker(tmp_path, 'short')


def test_real_paired_workers_are_readable_by_final_saved_audit(tmp_path):
    import numpy as np
    audit_spec = importlib.util.spec_from_file_location('actual_calibration_audit', SOURCE.with_name('assess.py'))
    audit = importlib.util.module_from_spec(audit_spec)
    audit_spec.loader.exec_module(audit)
    c = config()
    (tmp_path/'specs').mkdir()
    (tmp_path/'cases').mkdir()
    registered = []
    for clock, dt in c['clocks'].items():
        job = dict(key='isolated_'+clock, kind='single', preparation='isolated', radius=.3,
                   grid=32, clock=clock, dt=dt, spec=f'specs/{clock}.json')
        s = workflow.specification(c, job)
        s.update(extent=1.12, end=.00375, interval=.001875)
        workflow.write(tmp_path/job['spec'], s)
        registered.append(job)
    pins = {str(tmp_path/j['spec']):workflow.sha(tmp_path/j['spec']) for j in registered}
    workflow.write(tmp_path/'protocol.json', dict(config=c, jobs=registered, pinned_sha256=pins))
    for job in registered:
        workflow.worker(tmp_path, job['key'])
    result = audit.review(tmp_path)
    assert result['complete'] and result['passed'], result['errors']
    path = tmp_path/'cases'/registered[0]['key']/'initial.npz'
    with np.load(path) as z:
        assert z['phi'].dtype == np.float32
        assert z['phase_carry'].dtype == np.float64
    assert len(result['clock_pairs']) == 1


def test_failed_numerical_path_retains_failure_without_accepted_result(tmp_path):
    c = config()
    c['limits']['volume'] = 1e-12
    job = dict(key='failed', kind='single', preparation='isolated', radius=.3,
               grid=32, clock='coarse', dt=.001875, spec='specs/failed.json')
    s = workflow.specification(c, job)
    s.update(extent=1.12, end=.00375, interval=.001875)
    (tmp_path/'specs').mkdir()
    (tmp_path/'cases').mkdir()
    workflow.write(tmp_path/job['spec'], s)
    workflow.write(tmp_path/'protocol.json', dict(config=c, jobs=[job], pinned_sha256={}))
    with pytest.raises(FloatingPointError):
        workflow.worker(tmp_path, 'failed')
    output = tmp_path/'cases/failed'
    assert (output/'failure.json').is_file()
    assert not (output/'result.json').exists()
    assert json.loads((output/'progress.json').read_text())['state'] == 'failed'
