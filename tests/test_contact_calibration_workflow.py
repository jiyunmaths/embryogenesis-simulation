"""Prospective panel and real short worker-to-saved-audit checks."""
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest


REPO = Path(__file__).resolve().parents[1]
SOURCE = REPO/'archive/study-runs/2026-11-07-contact-calibration/run.py'
spec = importlib.util.spec_from_file_location('contact_workflow', SOURCE)
workflow = importlib.util.module_from_spec(spec)
spec.loader.exec_module(workflow)


def config():
    return json.loads((REPO/'docs/contact_calibration_config.json').read_text())


def test_bounded_panel_contains_matched_controls_and_unchanged_clocks():
    c=config(); jobs=workflow.jobs(c)
    assert len(jobs)==36 and len({j['key'] for j in jobs})==36
    assert sum(j['kind']=='single' for j in jobs)==4
    assert sum(j['kind']=='doublet' for j in jobs)==32
    groups={}
    for j in jobs:
        s=workflow.specification(c,j)
        key=(j['kind'],j['preparation'],j['branch'],j['grid'],j['adhesion'],j['repulsion'])
        groups.setdefault(key,[]).append(s['dt'])
        assert s['end']==3. and s['interval']==.075
        assert s['surface_tension']*s['interface_width']==pytest.approx(.085)
        assert s['mobility']*s['interface_width']==pytest.approx(.085)
        assert s['interface_width']/(2*s['extent']/s['grid']) >= 2.25
        assert s['adhesion']==j['adhesion'] and s['repulsion']==j['repulsion']
    assert len(groups)==18
    assert all(sorted(v)==[.0009375,.001875] for v in groups.values())
    assert {(b['adhesion'],b['repulsion']) for b in c['branches']}=={(0,3),(4,3),(8,6),(32,3)}


def short_job(c,clock,dt,*,kind='doublet',preparation='overlap',branch='stronger'):
    j=next(dict(j) for j in workflow.jobs(c) if j['kind']==kind and
        j['preparation']==preparation and j['branch']==branch and j['clock']==clock)
    j.update(key=f'{branch}_{clock}',grid=96,extent=.8,dt=dt,spec=f'specs/{branch}_{clock}.json')
    s=workflow.specification(c,j)
    s.update(end=.00375,interval=.001875)
    return j,s


def prepare_short(tmp_path, c, jobs):
    (tmp_path/'specs').mkdir(); (tmp_path/'cases').mkdir()
    for j,s in jobs: workflow.write(tmp_path/j['spec'],s)
    pins={str(tmp_path/j['spec']):workflow.sha(tmp_path/j['spec']) for j,s in jobs}
    workflow.write(tmp_path/'protocol.json',dict(config=c,jobs=[j for j,s in jobs],pinned_sha256=pins))


def test_doublet_worker_retains_physical_clock_carry_and_force_terms(tmp_path):
    c=config(); j,s=short_job(c,'coarse',.001875)
    prepare_short(tmp_path,c,[(j,s)])
    r=workflow.worker(tmp_path,j['key'])
    assert r['passed'] and all(r['initial_checks'].values())
    row=r['endpoint']
    assert row['time']==.00375
    assert row['physical_dt']==.001875 and row['mechanical_dt']==.00375
    assert row['physical_rhs_effective']['max_abs']==pytest.approx(2*row['force_effective']['max_abs'])
    assert row['adhesion']==32 and row['repulsion']==3
    assert len(row['high_core_fraction_of_target'])==2
    assert set(row['force_decomposition_effective']['terms'])=={
        'gradient','potential','volume','repulsion','adhesion'}
    assert not r['stationarity']['candidate_equilibrium']
    with np.load(tmp_path/'cases'/j['key']/'endpoint.npz') as z:
        metadata=json.loads(str(z['metadata']))
        assert z['phi'].dtype==np.float32 and z['phase_carry'].dtype==np.float64
    assert metadata['config']['adhesion']==32 and metadata['config']['dt']==.00375
    assert metadata['physical_dt']==.001875 and metadata['mobility']==2
    with pytest.raises(FileExistsError): workflow.worker(tmp_path,j['key'])


def test_real_paired_workers_pass_independent_saved_audit(tmp_path):
    c=config()
    pairs=[short_job(c,k,dt) for k,dt in c['clocks'].items()]
    prepare_short(tmp_path,c,pairs)
    for j,s in pairs: workflow.worker(tmp_path,j['key'])
    audit_spec=importlib.util.spec_from_file_location('contact_final_audit',SOURCE.with_name('assess.py'))
    audit=importlib.util.module_from_spec(audit_spec);audit_spec.loader.exec_module(audit)
    result=audit.review(tmp_path)
    assert result['complete'] and result['passed'],result['errors']
    assert len(result['clock_pairs'])==1
    assert result['clock_pairs'][0]['passed']
    assert not result['candidate_equilibria']


def test_initial_gap_and_material_errors_are_not_accepted(tmp_path):
    from embryo.contact_calibration_setup import make_case
    c=config();j,s=short_job(c,'coarse',.001875)
    row=workflow.observe(make_case(s))
    assert all(workflow.initial_checks(row,s,c['limits']).values())
    wrong=dict(s,adhesion=4.)
    assert not workflow.initial_checks(row,wrong,c['limits'])['pair_coefficients']
    changed=dict(row,axial_contour_geometry=dict(resolved=True,gap=.001))
    assert not workflow.initial_checks(changed,s,c['limits'])['initial_gap']
