"""Independent analytic and event checks for the prescribed panel runner."""
import math

import numpy as np
import pytest

from benchmarks import curved_contact_manufactured as B
from benchmarks.curved_contact_manufactured_panel import event_audit
from embryo.curved_contact_fixture import doublet_reference
from embryo.curved_contact_transport import integrate_midpoint


def test_independent_cap_equation_and_closed_limit():
    for d in (.8, 1.4, 1.8, 1.99, 2., 2.2):
        r, area, free, gap = B.analytic(d)
        expected = doublet_reference(d)
        assert r == pytest.approx(expected['radius'], abs=1e-13)
        assert area == pytest.approx(expected['contact_area'] or 0., abs=2e-13)
        assert gap == pytest.approx(expected['gap'], abs=1e-13)
        assert 0 < free <= 4*math.pi*r*r


def test_fixed_contact_is_only_control_with_artificial_gap_flux():
    for name in ('moving_finite', 'moving_impermeable'):
        assert B.geometry(12, name)(.5)[1][0, 1] == 0
    assert B.geometry(12, 'fixed_contact')(.5)[1][0, 1] > 0
    assert B.geometry(12, 'static')(.5)[1][0, 1] == B.geometry(12, 'static')(0.)[1][0, 1]


def test_event_brackets_are_measured_from_geometry(tmp_path):
    for clock in B.CLOCKS:
        result = integrate_midpoint(B.geometry(48, 'moving_finite'), B.INITIAL, (0, 1),
                                    1/clock, B.EVENTS, **B.options('moving_finite'))
        B.write_npz(tmp_path/f'moving_finite_n48_dt{clock}.npz', result)
    out = event_audit(tmp_path)
    assert out['analytic_topology_consistent'] and out['static_contact_constant']
    assert len(out['brackets']) == 6 and all(row['passed'] for row in out['brackets'])
    assert all(row['right']-row['left'] <= 1/row['clock']+1e-14 for row in out['brackets'])


def test_unaligned_clock_never_introduces_gap_flux():
    out = integrate_midpoint(B.geometry(12, 'moving_finite'), B.INITIAL, (0, 1),
                             .19, B.EVENTS, **B.options('moving_finite'))
    check = B.transport_audit(out, expect_gap=True, initial=B.INITIAL)
    assert check['transport_pass']
    assert check['gap_direct_conductance_max'] == check['gap_direct_transfer_max'] == 0.
    assert np.any(np.abs(check['gap_medium_transfer_01']) > 0)
