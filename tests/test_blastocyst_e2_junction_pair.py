import importlib

import numpy as np
import pytest


study = importlib.import_module('archive.study-reviews.2026-12-03-e2-junction-pair.replay')


def test_closed_rigid_receiver_returns_water_after_unloading():
    case = study.Case('rigid')
    a0, b0, k = 10., 4., 5.
    trace = study.run((case, 12, 'BDF'), inventory=a0, receiver=study.ReceivingPocket(b0, k))
    p = study.current_physics()
    resistance = 12*p.viscosity*(np.log(p.rim/p.inner)/(p.angle*case.gap**3) + 1/case.outlet**3)
    release = 1500
    v = trace['delivered_pL']
    exact = v[release]*np.exp(-k*(trace['seconds'][release:]-release)/(1000*resistance))
    assert 0 < v[-1] < v[release]
    np.testing.assert_allclose(v[release:], exact, atol=1e-10)
    np.testing.assert_allclose(trace['donor_pL'] + trace['neighbor_pL'], a0+b0, atol=1e-12)


def test_sustained_crossover_uses_final_reversal():
    minute = np.array([5, 10, 15, 20, 25, 30])
    assert study.crossover(minute, np.array([-2, 1, -1, 0, 3, 5])) == 20
    assert study.crossover(minute, np.array([-2, 1, -1, 1, 2, -3])) is None
    assert study.crossover(minute, np.array([-2, -1, -1, -1, 3, 5])) == pytest.approx(21.25)


def test_full_state_restart_preserves_contact_and_both_pocket_inventories():
    job = (study.Case('thicken'), 8, 'BDF')
    options = dict(inventory=10., receiver=study.ReceivingPocket(4., 2., .32),
                   full_pair_output=True)
    uninterrupted = study.run(job, duration_s=90, **options)
    before = study.run(job, duration_s=60, **options)
    after = study.run(job, duration_s=90, start_s=60, initial_state=before['final_state'], **options)
    np.testing.assert_array_equal(after['initial_state'], before['final_state'])
    for key in ('donor_pL','neighbor_pL','stored_pL','inlet_Pa','outlet_Pa'):
        np.testing.assert_allclose(after[key], uninterrupted[key][60:], rtol=0, atol=1e-9)
