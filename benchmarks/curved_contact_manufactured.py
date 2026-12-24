"""Registered prescribed curved-contact and finite-pool transport benchmark.

No free-vertex mechanics, remeshing, cavity, or physical contact law is run.
See docs/curved_contact_manufactured_protocol.md for scope and gates.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import time

import numpy as np
import scipy
from scipy.optimize import brentq

from embryo.curved_contact_fixture import doublet_reference, four_cell_fixture, mesh_readout
from embryo.curved_contact_transport import integrate_midpoint, integrate_radau

ROOT = Path(__file__).resolve().parents[1]
PROTOCOL = ROOT/'docs/curved_contact_manufactured_protocol.md'
MESHES = (12, 24, 48)
CLOCKS = (32, 64, 128)
EVENTS = (.25, .75)
OBSERVATIONS = np.linspace(0., 1., 17)
MESH_TIMES = (0., .125, .249, .251, .375, .5, .625, .749, .751, .875, 1.)
V = 4*math.pi/3
CAPACITIES = V*np.array([1., 1., 1., 1., 16.])
INITIAL = CAPACITIES*np.array([1., .1, .4, .2, .2])
CASES = ('moving_finite', 'moving_impermeable', 'fixed_contact', 'static')


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def analytic(d):
    """Independent polynomial form of the equal-volume sphere-cap reference."""
    if d >= 2.:
        return 1., 0., 4*math.pi, max(0., d-2.)
    z = d/2
    r = brentq(lambda x: 2*x**3+3*z*x**2-z**3-4., 1., 2**(1/3), xtol=5e-15)
    return r, math.pi*(r*r-z*z), 2*math.pi*r*(r+z), 0.


def separation(t):
    return 2.-.2*math.cos(2*math.pi*t)


def geometry(n, case, *, independent=False):
    """Coefficients for the declared control, including finite pool interfaces."""
    if case not in CASES:
        raise ValueError('unknown case')
    polygon_factor = 1. if n is None else (2*n)*math.sin(math.pi/n)/(2*math.pi)

    def values(d):
        if independent:
            return analytic(d)[1:3]
        a = doublet_reference(d)
        area = 0. if a['status'] == 'unresolved_tangency' else a['contact_area']
        if area is None:
            raise ValueError('unresolved precision in coefficient evaluation')
        r = a['radius']
        free = 4*math.pi*r*r if d >= 2. else 2*math.pi*r*(r+d/2)
        return area, free

    control_area, control_free = values(1.8)
    def callback(t):
        d = 1.8 if case == 'static' else separation(t)
        area, free = values(d)
        if case == 'fixed_contact':
            area = control_area
        areas = np.zeros((5, 5))
        areas[0, 1] = areas[1, 0] = polygon_factor*area
        areas[2, 3] = areas[3, 2] = polygon_factor*control_area
        areas[0, 4] = areas[4, 0] = areas[1, 4] = areas[4, 1] = free
        areas[2, 4] = areas[4, 2] = areas[3, 4] = areas[4, 3] = control_free
        return CAPACITIES.copy(), areas
    return callback


def options(case):
    return dict(n_cells=4, cell_permeability=.2,
                medium_permeability=0. if case == 'moving_impermeable' else .025)


def concentration(amounts):
    return np.asarray(amounts)/CAPACITIES


def write_npz(path, values):
    np.savez_compressed(path, **values)
    return sha(path)


def observe_at(result, times=OBSERVATIONS):
    indices = [int(np.argmin(abs(result['times']-t))) for t in times]
    if any(abs(result['times'][i]-t) > 2e-14 for i, t in zip(indices, times)):
        raise ValueError('common observation was not saved')
    return result['amounts'][indices]


def transport_audit(result, *, expect_gap, initial):
    t, m, flux, g = (result[k] for k in ('times', 'amounts', 'transfers', 'conductances'))
    dt = np.diff(t)
    gap = (t[:-1] >= EVENTS[0]) & (t[1:] <= EVENTS[1])
    crossed = any(lo < event < hi for lo, hi in zip(t[:-1], t[1:]) for event in EVENTS)
    event_boundaries = all(np.any(t == e) for e in EVENTS)
    balance = np.diff(m, axis=0) + flux.sum(axis=2)
    return {'mass_relative_drift': float(np.max(np.abs(m.sum(axis=1)-sum(initial)))/sum(initial)),
            'minimum_amount': float(np.min(m)), 'maximum_balance_error': float(np.max(abs(balance))),
            'maximum_antisymmetry_error': float(np.max(abs(flux+flux.transpose(0, 2, 1)))),
            'gap_intervals': int(np.count_nonzero(gap)),
            'gap_direct_conductance_max': float(np.max(abs(g[gap, 0, 1]))) if gap.any() else None,
            'gap_direct_transfer_max': float(np.max(abs(flux[gap, 0, 1]))) if gap.any() else None,
            'gap_medium_transfer_01': [float(flux[gap, i, 4].sum()) for i in (0, 1)],
            'event_boundaries_present': event_boundaries, 'event_crossed': crossed,
            'maximum_step': float(np.max(dt)),
            'transport_pass': bool(np.min(m) >= -1e-13 and
                np.max(abs(m.sum(axis=1)-sum(initial)))/sum(initial) <= 1e-12 and
                np.max(abs(balance)) <= 1e-11 and event_boundaries and not crossed and
                (not expect_gap or (gap.any() and np.all(g[gap, 0, 1] == 0.) and np.all(flux[gap, 0, 1] == 0.))))}


def run_transport(output):
    reference, tight, cases = {}, {}, {}
    for case in CASES:
        callback = geometry(None, case, independent=True)
        kwargs = options(case)
        for tolerance, store in ((1., reference), (.1, tight)):
            r = integrate_radau(callback, INITIAL, (0., 1.), 1/64, EVENTS,
                                observation_times=OBSERVATIONS, rtol=tolerance*1e-11,
                                atol=tolerance*1e-13, **kwargs)
            store[case] = r
            write_npz(output/f'reference_{case}_{"normal" if tolerance == 1. else "tight"}.npz', r)
    reference_differences = {c: float(np.max(abs(concentration(reference[c]['observed_amounts'])-
                                              concentration(tight[c]['observed_amounts'])))) for c in CASES}
    for n in MESHES:
        for clock in CLOCKS:
            for case in CASES:
                result = integrate_midpoint(geometry(n, case), INITIAL, (0., 1.), 1/clock, EVENTS, **options(case))
                report = transport_audit(result, expect_gap=case in ('moving_finite', 'moving_impermeable'), initial=INITIAL)
                observed = concentration(observe_at(result))
                report['maximum_concentration_error'] = float(np.max(abs(observed-concentration(reference[case]['observed_amounts']))))
                report['observed_concentration'] = observed.tolist()
                report['event_interval_direct_transfer'] = [float(result['transfers'][
                    (result['times'][:-1] >= lo)&(result['times'][1:] <= hi), 0, 1].sum())
                    for lo, hi in zip((0., *EVENTS), (*EVENTS, 1.))]
                report['saved_sha256'] = write_npz(output/f'{case}_n{n}_dt{clock}.npz', result)
                cases[f'{case}_n{n}_dt{clock}'] = report
    # Exact-area midpoint clocks distinguish chemical time error from mesh area.
    exact_clock = {}
    for clock in CLOCKS:
        result = integrate_midpoint(geometry(None, 'moving_finite'), INITIAL, (0., 1.), 1/clock, EVENTS, **options('moving_finite'))
        exact_clock[str(clock)] = concentration(observe_at(result)).tolist()
        write_npz(output/f'exact_area_dt{clock}.npz', result)
    # Deliberately unaligned unsplit clock crosses both events.
    shifted = integrate_midpoint(geometry(48, 'moving_finite'), INITIAL, (0., 1.), .19, EVENTS, **options('moving_finite'))
    shifted_audit = transport_audit(shifted, expect_gap=True, initial=INITIAL)
    shifted_audit['saved_sha256'] = write_npz(output/'shifted_clock.npz', shifted)
    controls = {}
    for n in MESHES:
        for clock in CLOCKS:
            equilibrium = CAPACITIES*.2
            for name, initial, opt in (('uniform', equilibrium, options('moving_finite')),
                                       ('zero', INITIAL, dict(n_cells=4, cell_permeability=0., medium_permeability=0.))):
                result = integrate_midpoint(geometry(n, 'moving_finite'), initial, (0., 1.), 1/clock, EVENTS, **opt)
                audit = transport_audit(result, expect_gap=True, initial=initial)
                audit['concentration_change_max'] = float(np.max(abs(concentration(result['amounts'])-concentration(initial))))
                audit['saved_sha256'] = write_npz(output/f'{name}_n{n}_dt{clock}.npz', result)
                controls[f'{name}_n{n}_dt{clock}'] = audit
    return dict(reference_tolerance_differences=reference_differences, cases=cases, exact_clock=exact_clock,
                controls=controls, shifted=shifted_audit,
                reference_transfers={c: reference[c]['transfers'][:, 0, 1].tolist() for c in CASES})


if __name__ == '__main__':
    raise SystemExit('Use the separate panel runner; this module contains the registered transport component.')
