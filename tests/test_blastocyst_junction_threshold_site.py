"""Fast tests of the junction-threshold study: the separate opening barrier and the scoring."""
import numpy as np
import pytest
from scipy.sparse import coo_matrix

from benchmarks import blastocyst_junction_threshold_site as jt
from benchmarks import blastocyst_pump_gate_site as pg


def ring(n, g):
    a = np.arange(n); b = (a + 1) % n
    return coo_matrix((np.r_[np.full(n, g), np.full(n, g)], (np.r_[a, b], np.r_[b, a])), shape=(n, n)).tocsr()


ARGS = lambda theta: (np.full(len(theta), 1e-3), ring(len(theta), 2e-3), np.ones(len(theta)), theta, 1., 200., 3., 100., 1e-8, (400.,))


def test_barrier_equal_to_theta_matches_the_pump_gate_race():
    theta = np.linspace(1., 1.4, 8)
    a, b = pg.Race(*ARGS(theta)).run(), jt.Race(*ARGS(theta), barrier=theta.copy()).run()
    assert a['order'] == b['order'] and a['ever_opened'] == b['ever_opened']
    assert a['marks']['400']['t'] == pytest.approx(b['marks']['400']['t'], rel=1e-9)


def test_barrier_moves_the_first_opening_and_delays_it():
    theta = np.linspace(1., 1.4, 8)
    base = jt.Race(*ARGS(theta)).run()
    barrier = theta.copy(); barrier[0] *= 2.
    out = jt.Race(*ARGS(theta), barrier=barrier).run()
    assert base['order'][0] == 0 and out['order'][0] == 1
    assert out['first']['t'] > base['first']['t']


def test_barrier_above_the_pump_limit_never_opens():
    theta = np.ones(4)
    out = jt.Race(*ARGS(theta), barrier=np.full(4, 5.)).run()
    assert out['reason'] == 'no opening' and out['ever_opened'] == 0


def res(kind, radius, share=1., contact=('a', 'b')):
    return dict(ever_opened=1, selected=dict(contact=list(contact), kind=kind, radius=radius, share=share, open=1))


def test_jobs_gates_and_score():
    js = jt.jobs()
    assert len(js) == 5 * 8 * 2 * 2 and len({jt.name(j) for j in js}) == len(js)
    def cell(j):
        if j['gap'] == 20.:
            return res(2 if j['tau'] < 1.75 else 1, .8, share=.4)
        return res(2, .85) if j['tau'] < 1.75 else res(1, .7, contact=('c', 'd'))
    table = {(j['seed'], j['tau'], j['gap'], j['rtol']): cell(j) for j in js}
    previous = {(s, g, h, r): (res(2, .85) if g == 'polar' else res(1, .7, contact=('c', 'd')))
                for s in jt.SEEDS for g in ('polar', 'basal') for h in jt.GAPS_NM for r in jt.RTOLS}
    assert jt.tolerance_gate(table)['passed'] and jt.reproduction_gate(table, previous)['passed']
    sc = jt.score(table, previous)
    assert sc['crossover'] == {str(s): 1.75 for s in jt.SEEDS}
    assert sc['outcomes'] == dict(J1=True, J2=False, J3=True, J4=True, J5=True, J6=True, J7=True, J8=True)
    for s in (1311, 1312):
        table[(s, 3., 50., 1e-6)] = res(2, .85, share=.5)
    out = jt.score(table, previous)['outcomes']
    assert out['J3'] is False and out['J6'] is False and out['J7'] is False and out['J1'] is True
    previous[(1311, 'polar', 50., 1e-6)] = res(2, .85, contact=('x', 'y'))
    assert not jt.reproduction_gate(table, previous)['passed']
