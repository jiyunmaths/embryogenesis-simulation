"""Physical clock contracts; no force model or mechanical trajectory."""
from dataclasses import FrozenInstanceError, replace
from fractions import Fraction
import json
import math

import pytest

from embryo.vertex_clock import ClockRequest, PhysicalClock


def advance(clock, cap, target, accepted=None):
    request = clock.request(cap, target)
    assert request is not None
    return clock.accept(request, request.requested_dt if accepted is None else accepted)


def test_solver_interval_and_representation_are_separate():
    clock = PhysicalClock.start()
    clock, _ = advance(clock, .1, .3)
    old = clock
    request = clock.request(.1, .3)
    clock, step = clock.accept(request, request.requested_dt/2)
    assert step.accepted_dt.hex() == (request.requested_dt/2).hex()
    assert clock.physical_time-old.physical_time == Fraction.from_float(step.accepted_dt)
    assert step.time_before == old.time
    assert step.native_endpoint == old.time+step.accepted_dt
    assert step.endpoint_after == float(clock.physical_time)
    assert step.to_dict() == step.diagnostics()
    assert json.loads(json.dumps(step.to_dict())) == step.to_dict()


def test_observation_keeps_exact_signed_residual_and_uses_it_next_time():
    clock = PhysicalClock.start()
    accepted = []
    for _ in range(3):
        clock, step = advance(clock, 1/3, 1.)
        accepted.append(step.accepted_dt)
    assert clock.time == 1.
    assert clock.request(1/3, 1.) is None
    assert clock.physical_time == sum(map(Fraction.from_float, accepted), Fraction())
    assert clock.physical_time != Fraction.from_float(1.)
    assert clock.representation_error != 0
    request = clock.request(2., 2.)
    assert request.requested_dt == float(Fraction.from_float(2.)-clock.physical_time)
    # The observation does not secretly assign physical_time to 1.
    restored = PhysicalClock.from_dict(json.loads(json.dumps(clock.to_dict())))
    assert restored == clock
    assert restored.physical_time != Fraction.from_float(1.)


def test_seventy_two_thousand_intervals_and_720_observations_do_not_rebase():
    clock = PhysicalClock.start()
    accepted = []
    residuals = []
    for observation in range(1, 721):
        target = observation/4
        while (request := clock.request(.0025, target)) is not None:
            # One representable restricted trial introduces finer dyadic bits
            # than the nominal cap. The residual must survive observations.
            h = 1e-7 if not accepted else request.requested_dt
            clock, step = clock.accept(request, h)
            accepted.append(step.accepted_dt)
        residuals.append(clock.representation_error)
        assert abs(clock.representation_error) <= Fraction.from_float(math.ulp(target))/2
    independent_sum = sum(map(Fraction.from_float, accepted), Fraction())
    assert len(accepted) >= 72_000
    assert clock.accepted_steps == len(accepted)
    assert clock.physical_time == independent_sum
    assert abs(independent_sum-180) <= Fraction.from_float(math.ulp(180.))/2
    assert abs(math.fsum(accepted)-180.) <= 1e-10
    assert clock.time == 180.
    assert any(residuals)


def test_nonzero_origin_observations_and_backtracked_steps_preserve_h():
    clock = PhysicalClock.start(170.)
    intervals = []
    for target in (170.25, 170.5, 170.75, 171.):
        while (request := clock.request(.032, target)) is not None:
            # A deterministic rejected-trial substitute: commit a quarter step
            # on alternating trials, without mutating the original request h.
            h = request.requested_dt/(4 if clock.accepted_steps % 2 else 1)
            clock, step = clock.accept(request, h)
            intervals.append(h)
            assert step.accepted_dt.hex() == h.hex()
    assert clock.time == 171.
    assert clock.elapsed == sum(map(Fraction.from_float, intervals), Fraction())
    assert abs(clock.elapsed-1) <= Fraction.from_float(math.ulp(171.))/2


def test_resume_with_nonzero_residual_matches_uninterrupted_state_and_steps():
    clock = PhysicalClock.start()
    for _ in range(3):
        clock, _ = advance(clock, 1/3, 1.)
    restored = PhysicalClock.from_dict(json.loads(json.dumps(clock.to_dict())))
    assert restored.representation_error
    for target in (1.25, 1.5, 1.75):
        while (request := clock.request(.013, target)) is not None:
            other = restored.request(.013, target)
            assert other == request
            h = request.requested_dt/2 if clock.accepted_steps % 7 == 0 else request.requested_dt
            clock, first = clock.accept(request, h)
            restored, second = restored.accept(other, h)
            assert first == second
            assert clock.to_dict() == restored.to_dict()


@pytest.mark.parametrize('cap', [0, -1, math.nan, math.inf, True, '0.1', 10**1000])
def test_invalid_caps_are_rejected_without_state_change(cap):
    clock = PhysicalClock.start()
    before = clock.to_dict()
    with pytest.raises(ValueError):
        clock.request(cap, 1.)
    assert clock.to_dict() == before


@pytest.mark.parametrize('h', [0, -1, math.nan, math.inf, True, '0.1', .11])
def test_invalid_accepted_intervals_are_transactional(h):
    clock = PhysicalClock.start()
    request = clock.request(.1, 1.)
    before = clock.to_dict()
    with pytest.raises(ValueError):
        clock.accept(request, h)
    assert clock.to_dict() == before


@pytest.mark.parametrize('target', [-1, math.nan, math.inf, True, '1'])
def test_invalid_targets_are_rejected(target):
    with pytest.raises(ValueError):
        PhysicalClock.start().request(.1, target)


def test_boundary_clips_request_without_altering_returned_interval():
    clock = PhysicalClock.start()
    request = clock.request(.8, .25)
    assert request.requested_dt == .25
    clock, step = clock.accept(request, .25)
    assert clock.time == .25 and step.observation_reached
    assert step.accepted_dt == .25
    assert clock.request(.8, .25) is None
    with pytest.raises(ValueError):
        clock.request(.8, 0.)


def test_smallest_positive_step_at_zero_is_representable():
    h = math.nextafter(0., 1.)
    clock, step = advance(PhysicalClock.start(), h, h)
    assert clock.time == h and clock.physical_time == Fraction.from_float(h)
    assert step.accepted_dt == h


def test_sub_ulp_request_and_backtrack_fail_closed_without_advancing():
    clock = PhysicalClock.start(1.)
    before = clock.to_dict()
    with pytest.raises(FloatingPointError, match='advance both'):
        clock.request(2**-54, 2.)
    request = clock.request(.1, 2.)
    with pytest.raises(FloatingPointError, match='advance both'):
        clock.accept(request, 2**-54)
    assert clock.to_dict() == before


@pytest.mark.parametrize('offset,h', [(-Fraction(1, 2**54), 3*2**-54),
                                     (Fraction(1, 2**54), 2**-53)])
def test_both_native_and_compensated_displays_must_advance(offset, h):
    # One fixture advances only native addition, the other only compensation.
    clock = PhysicalClock(Fraction(1)+offset, 0., 2)
    native = clock.time+h
    compensated = float(clock.physical_time+Fraction.from_float(h))
    assert (native > clock.time) != (compensated > clock.time)
    with pytest.raises(FloatingPointError, match='advance both'):
        clock.request(h, 2.)


def test_request_and_state_are_immutable_and_stale_requests_are_rejected():
    clock = PhysicalClock.start()
    request = clock.request(.1, 1.)
    with pytest.raises(FrozenInstanceError):
        clock.accepted_steps = 1
    with pytest.raises(FrozenInstanceError):
        request.requested_dt = .2
    changed, _ = clock.accept(request, .1)
    with pytest.raises(ValueError, match='stale'):
        changed.accept(request, .1)
    with pytest.raises(ValueError, match='altered'):
        clock.accept(replace(request, requested_dt=.2), .1)
    assert clock.time == 0 and clock.physical_time == 0


@pytest.mark.parametrize('mutation', [
    {'schema': 'unknown'}, {'accepted_steps': True}, {'accepted_steps': -1},
    {'physical_time_denominator': '3'}, {'physical_time_denominator': '0'},
    {'physical_time_numerator': '01'}, {'displayed_time_hex': '0x1p+0'},
    {'origin_hex': '-0x1p+0'}, {'extra': 1},
])
def test_invalid_or_inconsistent_serialized_state_fails(mutation):
    state = PhysicalClock.start().to_dict()
    state.update(mutation)
    with pytest.raises(ValueError):
        PhysicalClock.from_dict(state)
