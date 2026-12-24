"""Conservative scalar event screening; separate from the pinned gap pilot.

The caller is responsible for proving every supplied range enclosure on the
*actual fixed-phase trajectory*.  Point samples, including midpoints, are not
range certificates. This module does not integrate mesh dynamics or establish
physical opening. Times and coordinates are in caller-supplied model units.
"""
from dataclasses import dataclass, field
from math import isfinite
from typing import Callable


@dataclass(frozen=True)
class Bounds:
    """Enclosures of f and df/dt on a closed interval, supplied by caller."""
    value_low: float
    value_high: float
    derivative_low: float
    derivative_high: float


@dataclass(frozen=True)
class EventScreen:
    status: str  # clear, crossing, unresolved
    reason: str
    bracket: tuple[float, float] | None = None
    time: float | None = None
    evaluations: int = 0


def screen_downward_event(f: Callable[[float], float], t0: float, t1: float,
                          enclosure: Callable[[float, float], Bounds] | None,
                          *, time_tol: float = 1e-10, max_depth: int = 60,
                          max_intervals: int = 4096) -> EventScreen:
    """Find the earliest certified downward transverse zero of f in [t0,t1].

    A zero at t0 is included. A zero at t1 is included once by an event ledger.
    If an earlier interval cannot be certified, it is returned as unresolved
    even if a later sample suggests a crossing. Invalid enclosures fail closed.
    Numerical root brackets are certified only conditional on the caller's
    enclosures, its continuous f, and reliable floating-point evaluations.
    """
    if not (isfinite(t0) and isfinite(t1) and t0 < t1 and time_tol > 0
            and max_depth >= 1 and max_intervals >= 1):
        raise ValueError('invalid event screening interval or tolerances')
    if enclosure is None:
        return EventScreen('unresolved', 'no validated interval enclosure', (t0, t1))
    count = 0
    intervals = 0
    def evaluate(t):
        nonlocal count
        count += 1
        v = float(f(t))
        if not isfinite(v):
            raise ValueError('non-finite event value')
        return v
    def visit(a, b, fa, fb, depth):
        nonlocal intervals
        intervals += 1
        if intervals > max_intervals:
            return ('unresolved', 'interval budget exhausted', (a,b), None)
        try:
            q = enclosure(a, b)
            fields = (q.value_low, q.value_high, q.derivative_low, q.derivative_high)
            if (not all(isfinite(v) for v in fields) or q.value_low > q.value_high
                    or q.derivative_low > q.derivative_high
                    or min(fa, fb) < q.value_low
                    or max(fa, fb) > q.value_high):
                return ('unresolved', 'invalid enclosure', (a,b), None)
        except (ValueError, OverflowError, TypeError, AttributeError):
            return ('unresolved', 'invalid enclosure', (a,b), None)
        if fa < 0:
            return ('unresolved', 'interval starts in forbidden negative state', (a,b), None)
        # An interval known to be strictly positive contains no event. An initial
        # zero followed by a certified increase is also not a downward event.
        if q.value_low > 0 or (fa == 0 and q.derivative_low > 0):
            return ('clear', 'positive or increasing from zero', None, None)
        if fa == 0 and q.derivative_high < 0:
            return ('crossing', 'initial transverse downward zero', (a,a), a)
        # Strict monotonicity excludes earlier hidden roots. Narrow the bracket.
        if fa > 0 and fb <= 0 and q.derivative_high < 0:
            left,right,fleft,fright=a,b,fa,fb
            while right-left > time_tol:
                mid=left+(right-left)/2
                if mid == left or mid == right:
                    break
                fm=evaluate(mid)
                if fm > 0:
                    left,fleft=mid,fm
                else:
                    right,fright=mid,fm
            # An exact endpoint is not replaced with a nearby midpoint.
            root = b if fb == 0 else (left+right)/2
            return ('crossing', 'strictly decreasing bracket', (left,right), root)
        if depth >= max_depth or b-a <= time_tol:
            return ('unresolved', 'possible grazing, hidden roots, or insufficient enclosure', (a,b), None)
        mid=a+(b-a)/2
        if mid == a or mid == b:
            return ('unresolved', 'floating-point subdivision exhausted', (a,b), None)
        fm=evaluate(mid)
        first=visit(a,mid,fa,fm,depth+1)
        if first[0] != 'clear':
            return first
        return visit(mid,b,fm,fb,depth+1)
    try:
        fa,fb=evaluate(t0),evaluate(t1)
        outcome=visit(t0,t1,fa,fb,0)
    except (ValueError, OverflowError, FloatingPointError):
        return EventScreen('unresolved', 'non-finite or failed event evaluation', (t0,t1), evaluations=count)
    return EventScreen(*outcome, evaluations=count)


def transition_decision(kind: str, post_velocity_or_reaction: float, *, tol=1e-12) -> str:
    """A one-sided condition after a certified event; never silently switch.

    Opening requires positive open-phase gap velocity; closing requires a
    nonnegative bonded reaction. A negative closure reaction is explicitly an
    immediate re-release. Marginal states are left unresolved.
    """
    x=float(post_velocity_or_reaction)
    if not isfinite(x) or tol < 0:
        return 'unresolved'
    if kind == 'open':
        return 'accept' if x > tol else 'unresolved'
    if kind == 'close':
        if x < -tol:
            return 'immediate_rerelease'
        return 'accept' if x >= tol else 'unresolved'
    raise ValueError('kind must be open or close')


@dataclass
class EventLedger:
    """Deduplicate the same event at a shared timestep endpoint."""
    events: list[tuple[str, float]] = field(default_factory=list)
    def record(self, kind: str, t: float) -> bool:
        if kind not in ('open','close') or not isfinite(t):
            raise ValueError('invalid event')
        if self.events and t < self.events[-1][1]:
            raise ValueError('nonmonotone event clock')
        if self.events and (kind,t) == self.events[-1]:
            return False
        if self.events and t == self.events[-1][1]:
            raise ValueError('simultaneous reverse event requires explicit resolution')
        self.events.append((kind,t))
        return True


def admissible_midpoint_step(gap: float, initial_gap_velocity: float, h: float,
                             *, max_halvings: int = 60) -> tuple[float, float]:
    """Shorten a trial *before* any midpoint model evaluation if g_mid < 0.

    This protects only the Euler midpoint predictor, not the full trajectory or
    end state. A caller must separately certify and localize the closing event.
    A zero-gap state directed out of the domain cannot be integrated this way.
    """
    if not all(isfinite(v) for v in (gap, initial_gap_velocity, h)) or gap < 0 or h <= 0 or max_halvings < 0:
        raise ValueError('invalid open-phase trial')
    for _ in range(max_halvings+1):
        midpoint=gap+0.5*h*initial_gap_velocity
        if midpoint >= 0:
            return h, midpoint
        h *= 0.5
    raise RuntimeError('no admissible midpoint trial; resolve closing event')
