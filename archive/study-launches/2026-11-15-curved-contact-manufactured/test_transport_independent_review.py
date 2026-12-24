import importlib.util
from pathlib import Path

import numpy as np
import pytest

from benchmarks.curved_contact_manufactured import geometry, INITIAL, options
from embryo.curved_contact_transport import integrate_midpoint

PATH = Path(__file__).with_name('transport_independent_review.py')
spec = importlib.util.spec_from_file_location('independent_curved_transport_review', PATH)
R = importlib.util.module_from_spec(spec)
spec.loader.exec_module(R)


def save_path(tmp_path, dt):
    result=integrate_midpoint(geometry(48,'moving_finite'),INITIAL,(0.,1.),dt,(.25,.75),**options('moving_finite'))
    path=tmp_path/'case.npz'
    np.savez(path,**result)
    return path,result


def test_shifted_schedule_does_not_require_common_observation_clock(tmp_path):
    path,_=save_path(tmp_path,.19)
    with pytest.raises(ValueError,match='common observation'):
        R.audit_raw(path,'moving_finite',48,.19,INITIAL)
    result=R.audit_raw(path,'moving_finite',48,.19,INITIAL,require_common_observations=False)
    assert result['valid']
    assert result['direct_gap_zero'] and result['gap_intervals'] > 0
    assert result['volume_residual'] < 1e-12


def test_required_arrays_and_event_clock_are_not_optional(tmp_path):
    path,result=save_path(tmp_path,1/32)
    np.savez(path,**{k:v for k,v in result.items() if k != 'transfers'})
    with pytest.raises(ValueError,match='missing arrays'):
        R.audit_raw(path,'moving_finite',48,1/32,INITIAL)
    result['event_times']=np.array([.25,.8])
    np.savez(path,**result)
    with pytest.raises(ValueError,match='wrong event'):
        R.audit_raw(path,'moving_finite',48,1/32,INITIAL)


def test_large_step_cannot_be_misreported_as_a_fine_clock(tmp_path):
    path,_=save_path(tmp_path,1/32)
    with pytest.raises(ValueError,match='invalid clock'):
        R.audit_raw(path,'moving_finite',48,1/64,INITIAL)


def test_corrupt_flux_or_capacity_fails_reconstructed_checks(tmp_path):
    path,result=save_path(tmp_path,1/32)
    result['transfers'][0,0,1] += .01
    np.savez(path,**result)
    r=R.audit_raw(path,'moving_finite',48,1/32,INITIAL)
    assert not r['valid'] and r['balance_error'] > .001 and r['antisymmetry_error'] > .001
    result['transfers'][0,0,1] -= .01
    result['capacities'][0,0] += .1
    np.savez(path,**result)
    r=R.audit_raw(path,'moving_finite',48,1/32,INITIAL)
    assert not r['valid'] and r['capacity_error'] > .01


def test_missing_complete_panel_cannot_be_reported_as_success(tmp_path):
    with pytest.raises(FileNotFoundError):
        R.review(tmp_path)
