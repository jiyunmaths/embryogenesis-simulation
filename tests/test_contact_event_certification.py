import math

import pytest

from embryo.contact_event_certification import (
    Bounds, EventLedger, admissible_midpoint_step, screen_downward_event,
    transition_decision,
)


def polynomial(a, b, c):
    """Exact quadratic range extrema on each requested interval (analytic test only)."""
    def value(t):
        return (a*t+b)*t+c
    def enclosure(l, r):
        points=[l, r]
        if a:
            stationary=-b/(2*a)
            if l < stationary < r:
                points.append(stationary)
        values=[value(t) for t in points]
        derivatives=[2*a*l+b, 2*a*r+b]
        return Bounds(min(values), max(values), min(derivatives), max(derivatives))
    return value,enclosure


def test_transverse_interior_and_exact_endpoint():
    f,b=polynomial(0,-1,.375)
    result=screen_downward_event(f,0,1,b,time_tol=1e-12)
    assert result.status=='crossing'
    assert result.bracket[0] <= .375 <= result.bracket[1]
    assert abs(result.time-.375)<1e-12
    f,b=polynomial(0,-1,1)
    result=screen_downward_event(f,0,1,b)
    assert result.status=='crossing' and result.time == 1
    ledger=EventLedger()
    assert ledger.record('open',result.time)
    assert not ledger.record('open',result.time)
    assert ledger.events == [('open',1)]
    with pytest.raises(ValueError):
        ledger.record('close',1)


def test_two_roots_are_not_missed_by_equal_positive_endpoints():
    f,b=polynomial(1,-1,3/16) # roots 1/4, 3/4
    assert f(0)>0 and f(1)>0
    result=screen_downward_event(f,0,1,b,time_tol=1e-12)
    assert result.status=='crossing'
    assert result.bracket[0] <= .25 <= result.bracket[1]
    assert abs(result.time-.25)<1e-12


def test_grazing_zero_and_unknown_enclosures_are_unresolved():
    f,b=polynomial(1,-1,.25)
    result=screen_downward_event(f,0,1,b,time_tol=1e-8)
    assert result.status=='unresolved'
    assert result.bracket[0] <= .5 <= result.bracket[1]
    assert screen_downward_event(f,0,1,None).status=='unresolved'
    assert screen_downward_event(f,0,1,lambda a,b: Bounds(1,2,-1,1)).status=='unresolved'


def test_initial_zero_and_force_corner_zero_need_one_sided_checks():
    f,b=polynomial(0,-1,0)
    x=screen_downward_event(f,0,1,b)
    assert x.status=='crossing' and x.time==0
    assert transition_decision('open',.1)=='accept'
    assert transition_decision('open',0)=='unresolved'
    f,b=polynomial(0,1,0)
    assert screen_downward_event(f,0,1,b).status=='clear'
    # The left side of a forcing corner ends in an exact zero. The caller must
    # separately solve the right-sided post-event velocity, not reuse left data.
    f,b=polynomial(0,-1,.5)
    corner=screen_downward_event(f,0,.5,b)
    assert corner.status=='crossing' and corner.time==.5
    assert transition_decision('open',-.1)=='unresolved'


def test_immediate_re_release_is_explicit_and_marginal_unresolved():
    assert transition_decision('close',-.1)=='immediate_rerelease'
    assert transition_decision('close',.1)=='accept'
    assert transition_decision('close',0)=='unresolved'
    assert transition_decision('close',float('nan'))=='unresolved'


def test_negative_midpoint_is_rejected_before_force_evaluation():
    dt,midpoint=admissible_midpoint_step(.1,-1.,1.)
    assert dt==.125 and midpoint==pytest.approx(.0375)
    with pytest.raises(RuntimeError):
        admissible_midpoint_step(0,-1,1,max_halvings=4)
    with pytest.raises(ValueError):
        admissible_midpoint_step(-.1,-1,1)


def test_inadmissible_initial_negative_and_nonfinite_are_unresolved():
    f,b=polynomial(0,-1,-1)
    assert screen_downward_event(f,0,1,b).status=='unresolved'
    assert screen_downward_event(lambda _: math.nan,0,1,lambda a,b: Bounds(0,1,0,1)).status=='unresolved'


def test_uninformative_bounds_fail_closed_with_finite_budget():
    result = screen_downward_event(lambda t: 1., 0, 1,
        lambda a,b: Bounds(0, 1, -1, 1), max_intervals=20)
    assert result.status == 'unresolved'
    assert result.reason in ('interval budget exhausted', 'possible grazing, hidden roots, or insufficient enclosure')
    assert result.evaluations <= 24


def test_near_zero_inconsistent_enclosure_does_not_certify():
    invalid = lambda a,b: Bounds(1e-13, 1e-13, 0, 0)
    assert screen_downward_event(lambda t: -1e-13,0,1,invalid).status == 'unresolved'
    assert screen_downward_event(lambda t: 0.,0,1,invalid).status == 'unresolved'
