"""Fast tests of the pump-gate study: contact types, gates, the fixed volume stop and scoring."""
import numpy as np
import pytest
from scipy.sparse import coo_matrix

from benchmarks import blastocyst_pump_gate_site as pg
from benchmarks import blastocyst_nucleation_race as race


def test_contact_types_and_gates():
    pairs = [['a', 'b'], ['b', 'c'], ['c', 'd'], ['d', 'e']]
    rim = np.array([True, False, False, False])
    kind, outer = pg.contact_types(pairs, rim)
    assert outer == {'a', 'b'} and kind.tolist() == [2, 1, 0, 0]
    snap = dict(seal_factor=1., supply=np.array([.9, .8, .7, .6]))
    np.testing.assert_allclose(pg.gate('supply', snap, kind), [.9, .8, .7, .6])
    np.testing.assert_allclose(pg.gate('uniform', snap, kind), 1.)
    np.testing.assert_allclose(pg.gate('polar', snap, kind), [1., .5, 0., 0.])
    np.testing.assert_allclose(pg.gate('basal', snap, kind), [.5, 1., 0., 0.])


def ring(n, g):
    a = np.arange(n); b = (a + 1) % n
    return coo_matrix((np.r_[np.full(n, g), np.full(n, g)], (np.r_[a, b], np.r_[b, a])), shape=(n, n)).tocsr()


def test_mark_crossed_by_a_new_seed_is_still_recorded():
    # marks placed so that seed additions, not growth, cross them: the v1 runner would miss these
    n = 6
    vs = race.seed_volume(1.)
    marks = (1.5 * vs, 3.2 * vs)
    theta = np.array([1., 1., 1., 1.0001, 1.0002, 5.])
    model = pg.Race(np.full(n, 1e-9), ring(n, 1e-15), np.ones(n), theta, 1., 100., 3., 50., 1e-8, marks)
    out = model.run()
    assert out['reason'] == 'volume reached' and set(out['marks']) == {f'{m:g}' for m in marks} | {'end'}


def test_matches_v1_race_when_no_mark_is_crossed_by_a_seed():
    n = 8
    theta = np.linspace(1., 1.4, n)
    args = (np.full(n, 1e-3), ring(n, 2e-3), np.ones(n), theta, 1., 200., 3., 100., 1e-8, (400.,))
    a, b = race.Race(*args), pg.Race(*args)
    ra, rb = a.run(), b.run()
    assert ra['ever_opened'] == rb['ever_opened'] and ra['closures'] == rb['closures']
    assert ra['marks']['400']['t'] == pytest.approx(rb['marks']['400']['t'], rel=1e-6)


def test_gate_with_zero_source_never_opens_those_contacts_alone():
    n = 4
    source = np.array([1., 0., 0., 0.])
    model = pg.Race(np.full(n, 1e-3), ring(n, 1e-15), source, np.ones(n), 1., 100., 3., 50., 1e-8, (50.,))
    out = model.run()
    assert out['order'] == [0] and out['ever_opened'] == 1


def test_jobs_gate_and_score():
    js = pg.jobs()
    assert len(js) == 5 * 4 * 2 * 2 and len({pg.name(j) for j in js}) == len(js)
    def res(kind, radius, q=.01, share=1., contact=('a', 'b')):
        return dict(ever_opened=1, selected=dict(contact=list(contact), kind=kind, radius=radius, theta_quantile=q,
                                                 share=share, open=1))
    spec = dict(supply=res(2, .9), uniform=res(0, .4), polar=res(2, .88), basal=res(1, .7))
    table = {(j['seed'], j['gate'], j['gap'], j['rtol']): spec[j['gate']] for j in js}
    assert pg.tolerance_gate(table)['passed']
    assert pg.score(table)['outcomes'] == dict(G1=True, G2=True, G3=True, G4=True, G5=True, G6=True, G7=True)
    for s in (1311, 1312):
        table[(s, 'basal', 50., 1e-6)] = res(2, .95, share=.5)
    out = pg.score(table)['outcomes']
    assert out['G3'] is False and out['G5'] is False and out['G6'] is False and out['G7'] is False and out['G1'] is True
    assert pg.tolerance_gate(table)['agree'] == 40
    for s in (1311, 1312, 1313):
        table[(s, 'basal', 50., 1e-8)] = res(2, .95, contact=('x', 'y'))
    assert not pg.tolerance_gate(table)['passed']
