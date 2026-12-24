"""Scorer and reduced-model checks for inflow-limit-v1 on made-up tables (no outcome of the study)."""
import numpy as np
from benchmarks import inflow_limit as m

GOOD = dict(budgets=True, sensible=True, growth=True, sourced=True)


def table(**changes):
    t = {a: dict(gates=dict(GOOD), v12=200., v24=300., excess_max=.001, pump_osmol_m2_s=1e-6) for a in
         ('measured', 'fitted', 'leak-lo', 'leak-hi', 'leak-cal', 'water-cal', 'cap-cal')}
    for k, v in changes.items():
        t[k.replace('_', '-')].update(v)
    return t


def test_scorer_on_made_up_tables():
    rows = [dict(error=[.05, .10])]
    t = table(leak_lo=dict(v12=400., gates=dict(GOOD, growth=False)), leak_hi=dict(v12=900., gates=dict(GOOD, growth=False)),
              leak_cal=dict(pump_osmol_m2_s=1e-7, gates=dict(GOOD, sourced=False)),
              water_cal=dict(v24=220., gates=dict(GOOD, growth=False, sourced=None)))
    o = m.score(rows, t)
    assert o == dict(W1=True, W2=True, W3=True, W4=True, W5=True, W6=True, W7=True, W8=True)
    t['cap-cal']['gates']['sensible'] = False
    o = m.score([dict(error=[.05, .20])], t)
    assert (o['W1'], o['W6'], o['W8']) == (False, False, False)
    assert abs(m.brier(dict(W1=True, W2=False)) - ((.5) ** 2 + .9 ** 2) / 2) < 1e-12


def test_leak_dominated_limit_is_the_live_law():
    shape, gate = (5., .667), 1.
    q = 1e-3 * m.RT * 1e6                                         # a pump far above any arm: leak-dominated
    a = m.simulate(shape, gate, pump_area=q, ps=q / m.STALL, hours=6.)
    b = m.simulate(shape, gate, hours=6.)
    assert abs(m.at(a, 6.) / m.at(b, 6.) - 1.) < 2e-3
    assert a['water_budget'] < 1e-6 and a['solute_budget'] < 1e-6


def test_capacity_arm_delivers_pump_over_bath_concentration():
    total = 3e6                                                   # Pa um^3 / s
    r = m.simulate((5., .667), 1., pump_total=total, ps=0., hours=10.)
    rate = (m.at(r, 9.) - m.at(r, 7.)) / 2. * 1000. / 3600.       # um^3 / s
    assert abs(rate / (total / m.PI0) - 1.) < .01


def test_pressure_matches_live_shell_law():
    from embryo import live_cavity as lc
    for v in (3e3, 1e5, 5e5):
        assert abs(m.pressure(v) - 2. * m.WALL / np.cbrt(3. * v / (4. * np.pi)) - lc.shell_pressure(v, 40., 400., 40000.)) < 1e-9
