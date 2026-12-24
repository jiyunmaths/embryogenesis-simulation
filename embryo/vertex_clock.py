"""Physical-time bookkeeping for adaptive vertex mechanics.

The solver's accepted interval is never replaced by an observation increment.
Instead, finite binary64 intervals are accumulated as exact dyadic rationals.
The displayed time is their correctly rounded binary64 sum. An observation is
reached when that display equals its declared binary64 target; the exact signed
residual is retained when requesting the next interval. There is no rebase,
endpoint snap, tolerance, force calculation or physical-state update here.

Both the ordinary ``display + h`` and the accumulated display must advance.
This deliberately fails closed for sub-ULP steps. Immutable requests/states let
a caller discard rejected solver trials without advancing the clock. A saved
clock alone is not a resumable mechanical trajectory.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
import math
from numbers import Real


def _finite(value, name):
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValueError(f'{name} must be a finite real number')
    try:
        result = float(value)
    except (OverflowError, ValueError) as error:
        raise ValueError(f'{name} must be finite') from error
    if not math.isfinite(result):
        raise ValueError(f'{name} must be finite')
    return result


def _positive(value, name):
    result = _finite(value, name)
    if result <= 0:
        raise ValueError(f'{name} must be positive')
    return result


def _integer_text(value, name):
    if not isinstance(value, str):
        raise ValueError(f'{name} must be a canonical decimal integer string')
    try:
        result = int(value)
    except ValueError as error:
        raise ValueError(f'Invalid {name}') from error
    if str(result) != value:
        raise ValueError(f'Noncanonical {name}')
    return result


@dataclass(frozen=True)
class ClockRequest:
    """One proposal bound to an immutable clock state and observation target."""

    state: 'PhysicalClock'
    cap: float
    target: float
    requested_dt: float


@dataclass(frozen=True)
class ClockStep:
    """Separate the unchanged physical interval from clock representation."""

    time_before: float
    requested_dt: float
    accepted_dt: float
    observation_endpoint: float
    native_endpoint: float
    endpoint_after: float
    physical_time_before: Fraction
    physical_time_after: Fraction

    @property
    def representation_error(self):
        return Fraction.from_float(self.endpoint_after)-self.physical_time_after

    @property
    def observation_reached(self):
        return self.endpoint_after == self.observation_endpoint

    def diagnostics(self):
        """JSON/disk-column safe evidence; exact integers use decimal strings."""
        error = self.representation_error
        return dict(time_before=self.time_before, requested_dt=self.requested_dt,
            accepted_dt=self.accepted_dt, observation_endpoint=self.observation_endpoint,
            native_endpoint=self.native_endpoint, endpoint_after=self.endpoint_after,
            accumulated_endpoint_correction=self.endpoint_after-self.native_endpoint,
            physical_time_numerator=str(self.physical_time_after.numerator),
            physical_time_denominator=str(self.physical_time_after.denominator),
            representation_error_numerator=str(error.numerator),
            representation_error_denominator=str(error.denominator),
            observation_reached=self.observation_reached)

    def to_dict(self):
        """Alias for :meth:`diagnostics`, including exact integer strings."""
        return self.diagnostics()


@dataclass(frozen=True)
class PhysicalClock:
    """Exact accepted physical time with a strictly advancing float display.

    Use ``request(cap, target)`` before calling a solver. Commit only a returned
    accepted interval via ``accept(request, h)``; retain the original clock if a
    solver rejects or raises. The returned state and physical vertices should
    be committed together by the caller after its required acceptance checks.
    """

    physical_time: Fraction
    origin: float = 0.
    accepted_steps: int = 0

    def __post_init__(self):
        if not isinstance(self.physical_time, Fraction):
            raise ValueError('physical_time must be an exact Fraction')
        denominator = self.physical_time.denominator
        if denominator & (denominator-1) or denominator > (1 << 1074):
            raise ValueError('physical_time must be a sum of finite binary64 values')
        origin = _finite(self.origin, 'origin')
        if origin < 0 or self.physical_time < Fraction.from_float(origin):
            raise ValueError('Physical time cannot precede its nonnegative origin')
        if isinstance(self.accepted_steps, bool) or not isinstance(self.accepted_steps, int) or self.accepted_steps < 0:
            raise ValueError('accepted_steps must be a nonnegative integer')
        try:
            displayed = float(self.physical_time)
        except OverflowError as error:
            raise ValueError('Physical time has no finite binary64 display') from error
        if not math.isfinite(displayed):
            raise ValueError('Physical time has no finite binary64 display')
        if self.accepted_steps == 0 and self.physical_time != Fraction.from_float(origin):
            raise ValueError('An unused clock must be at its exact origin')

    @classmethod
    def start(cls, time=0.):
        origin = _finite(time, 'time')
        return cls(Fraction.from_float(origin), origin, 0)

    @property
    def time(self):
        return float(self.physical_time)

    @property
    def elapsed(self):
        return self.physical_time-Fraction.from_float(float(self.origin))

    @property
    def representation_error(self):
        return Fraction.from_float(self.time)-self.physical_time

    def request(self, cap, target):
        """Request from the exact physical remainder, carrying earlier residuals.

        A remainder is rounded once to binary64 because that is the solver's
        interval type. This may straddle the exact target by rounding, but its
        displayed endpoint must never cross the observation. Returning ``None``
        means the target is already represented, not that physical time was
        silently assigned to it.
        """
        cap = _positive(cap, 'cap')
        target = _finite(target, 'target')
        if target < self.time:
            raise ValueError('Observation target precedes the displayed clock')
        if target == self.time:
            return None
        remaining = Fraction.from_float(target)-self.physical_time
        if remaining <= 0:
            raise ValueError('Observation has no positive physical remainder')
        requested = min(cap, float(remaining))
        proposal = ClockRequest(self, cap, target, requested)
        self._endpoints(requested, target)
        return proposal

    def _endpoints(self, h, target):
        native = self.time+h
        physical = self.physical_time+Fraction.from_float(h)
        try:
            endpoint = float(physical)
        except OverflowError as error:
            raise FloatingPointError('Physical endpoint overflowed') from error
        if not math.isfinite(native) or not math.isfinite(endpoint):
            raise FloatingPointError('Nonfinite clock endpoint')
        if native <= self.time or endpoint <= self.time:
            raise FloatingPointError('Accepted interval cannot advance both clock representations')
        if endpoint > target:
            raise FloatingPointError('Physical interval crosses the displayed observation target')
        return native, physical, endpoint

    def accept(self, request, accepted_dt):
        """Validate a trial transactionally and return a new clock plus evidence."""
        if not isinstance(request, ClockRequest) or request.state != self:
            raise ValueError('Clock request belongs to a different or stale state')
        expected = self.request(request.cap, request.target)
        if expected != request:
            raise ValueError('Clock request was altered')
        h = _positive(accepted_dt, 'accepted_dt')
        if h > request.requested_dt:
            raise ValueError('Accepted interval exceeds the requested interval')
        native, physical, endpoint = self._endpoints(h, request.target)
        new = PhysicalClock(physical, self.origin, self.accepted_steps+1)
        record = ClockStep(self.time, request.requested_dt, h, request.target,
                           native, endpoint, self.physical_time, physical)
        return new, record

    def to_dict(self):
        """Lossless clock-only state; solver vertices/budgets are not included."""
        return dict(schema='vertex-physical-clock-v1', origin_hex=float(self.origin).hex(),
            physical_time_numerator=str(self.physical_time.numerator),
            physical_time_denominator=str(self.physical_time.denominator),
            displayed_time_hex=self.time.hex(), accepted_steps=self.accepted_steps)

    @classmethod
    def from_dict(cls, data):
        keys={'schema','origin_hex','physical_time_numerator','physical_time_denominator',
              'displayed_time_hex','accepted_steps'}
        if not isinstance(data, dict) or set(data) != keys or data['schema'] != 'vertex-physical-clock-v1':
            raise ValueError('Unknown or incomplete clock state schema')
        numerator=_integer_text(data['physical_time_numerator'],'physical_time_numerator')
        denominator=_integer_text(data['physical_time_denominator'],'physical_time_denominator')
        if denominator <= 0:
            raise ValueError('Physical time denominator must be positive')
        try:
            origin=float.fromhex(data['origin_hex'])
            displayed=float.fromhex(data['displayed_time_hex'])
        except (TypeError, ValueError, OverflowError) as error:
            raise ValueError('Malformed clock display/origin') from error
        result=cls(Fraction(numerator,denominator),origin,data['accepted_steps'])
        if result.to_dict() != data or displayed != result.time:
            raise ValueError('Clock state is inconsistent or noncanonical')
        return result
