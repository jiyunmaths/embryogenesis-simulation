"""Fast tests of the seed-spread study: per-contact seed volume, deviates and scoring."""
import numpy as np
import pytest
from scipy.sparse import coo_matrix

from benchmarks import blastocyst_seed_spread_site as ss
from benchmarks import blastocyst_junction_threshold_site as jt
from benchmarks import blastocyst_nucleation_race as race


def ring(n, g):
    a = np.arange(n); b = (a + 1) % n
    return coo_matrix((np.r_[np.full(n, g), np.full(n, g)], (np.r_[a, b], np.r_[b, a])), shape=(n, n)).tocsr()


ARGS = lambda theta: (np.full(len(theta), 1e-3), ring(len(theta), 2e-3), np.ones(len(theta)), theta, 1., 200., 3., 100., 1e-8, (400.,))


def test_equal_seeds_match_the_junction_race():
    theta = np.linspace(1., 1.4, 8)
    a, b = jt.Race(*ARGS(theta), barrier=theta.copy()).run(), ss.Race(*ARGS(theta), barrier=theta.copy()).run()
    assert a['order'] == b['order'] and a['ever_opened'] == b['ever_opened'] and a['closures'] == b['closures']
    assert a['marks']['400']['t'] == pytest.approx(b['marks']['400']['t'], rel=1e-9)


def test_larger_seed_opens_first_at_its_own_volume_and_pressure_is_continuous():
    n = 6
    theta = np.ones(n)
    scale = np.ones(n); scale[3] = 1.2
    logseed = np.log(race.seed_volume(1.)) + 3 * np.log(scale)
    model = ss.Race(*ARGS(theta), barrier=theta / scale, logseed=logseed)
    out = model.run()
    assert out['order'][0] == 3
    model.opened[:] = False; model.opened[3] = True; model.logv[3] = logseed[3]; model.prepare()
    assert model.pocket_pressure(model.logv[model.o])[0] == pytest.approx(model.p0 / 1.2, rel=1e-12)


def test_deviates_are_shared_across_sigma_and_differ_between_draws():
    a, b, c = ss.deviates(1311, 0, 50), ss.deviates(1311, 0, 50), ss.deviates(1311, 1, 50)
    assert np.array_equal(a, b) and not np.array_equal(a, c)


def res(index, kind, radius, theta=.78, share=1., first=None):
    return dict(ever_opened=1, first=dict(contact=index if first is None else first),
                selected=dict(index=index, contact=[str(index), 'x'], kind=kind, radius=radius, theta=theta, share=share, open=1))


def test_jobs_gates_and_score():
    js = ss.jobs()
    assert len(js) == 5 * 2 * 2 * (1 + 4 * 9) and len({ss.name(j) for j in js}) == len(js)
    def cell(j):
        if j['sigma'] == 0:
            return res(0, 2, .85)
        if j['gap'] == 20.:
            return res(1 + j['draw'], 1, .6, share=.4)
        return res(1 + j['draw'], 1 if j['arm'] == 'sealed' or j['draw'] < 3 else 2, .6 if j['draw'] else .7)
    table = {ss.key(j): cell(j) for j in js}
    polar = {(s, 'polar', h, 1e-6): res(0, 2, .85) for s in ss.SEEDS for h in ss.GAPS_NM}
    sealed = {(s, 2., h, 1e-6): res(0, 2, .85) for s in ss.SEEDS for h in ss.GAPS_NM}
    assert ss.tolerance_gate(table)['passed'] and ss.reproduction_gate(table, polar, sealed)['passed']
    sc = ss.score(table)
    assert sc['stats']['moved'] == 1. and sc['stats']['open_oi'] == pytest.approx(3 / 8)
    assert sc['outcomes'] == dict(S1=True, S2=True, S3=True, S4=True, S5=False, S6=False, S7=True, S8=False, S9=False)
    sealed[(1311, 2., 50., 1e-6)] = res(9, 1, .6)
    assert not ss.reproduction_gate(table, polar, sealed)['passed']
    for j in js[:200]:
        table[ss.key(j)] = dict(error='x')
    assert ss.score(table)['outcomes']['S1'] is None
