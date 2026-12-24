"""Fast tests of the inner-contact study: the scaled network, the no-seed barrier and the scoring."""
import numpy as np
import pytest

from benchmarks import blastocyst_inner_contact_site as ic
from benchmarks import blastocyst_nucleation_race as race


def snap():
    n = 4
    xyz = np.array([[0., 0, 0], [10, 0, 0], [20, 0, 0], [30, 0, 0]])
    return dict(area_um2=np.full(n, 300.), xyz_um=xyz, edge=np.array([[0, 1], [1, 2], [2, 3]]), length_um=np.full(3, 10.))


def test_only_edges_touching_inner_inner_contacts_are_scaled():
    s, kind = snap(), np.array([2, 1, 0, 0])
    k, full = ic.inner_network(s, kind, 1.)
    k0, ref = race.network(s, ic.GAP_NM)
    np.testing.assert_allclose(full.toarray(), ref.toarray())
    _, scaled = ic.inner_network(s, kind, .01)
    assert scaled[0, 1] == pytest.approx(full[0, 1])
    assert scaled[1, 2] == pytest.approx(.01 * full[1, 2]) and scaled[2, 3] == pytest.approx(.01 * full[2, 3])
    np.testing.assert_allclose(scaled.toarray(), scaled.toarray().T)


def res(index, kind, radius=.6, share=1.):
    return dict(ever_opened=1, selected=dict(index=index, contact=[str(index), 'x'], kind=kind, radius=radius, share=share, open=1))


def test_jobs_gates_and_score():
    js = ic.jobs()
    assert len(js) == 5 * 5 * 2 * 2 * 9 and len({ic.name(j) for j in js}) == len(js)
    def cell(j):
        inner = j['constraint'] == 'none' and j['draw'] == 0
        if j['constraint'] == 'gap-0.1' and j['sigma'] == .1 and j['draw'] == 1:
            inner = True
        return res(j['draw'], 0 if inner else (1 if j['arm'] == 'sealed' or j['draw'] % 2 else 2), .3 if inner else .6)
    table = {ic.key(j): cell(j) for j in js}
    previous = {(j['seed'], j['arm'], j['sigma'], j['draw'], 50., 1e-6): cell(j) for j in js if j['constraint'] == 'none'}
    assert ic.tolerance_gate(table)['passed'] and ic.reproduction_gate(table, previous)['passed']
    sc = ic.score(table)
    assert sc['stats']['inner']['none']['0.03'] == pytest.approx(1 / 8) and sc['stats']['inner']['gap-0.1']['0.1'] == pytest.approx(1 / 8)
    assert sc['stats']['compared'] == 35 and sc['stats']['changed'] == 0
    assert sc['outcomes'] == dict(I1=True, I2=True, I3=True, I4=True, I5=True, I6=True, I7=False, I8=True)
    previous[(1311, 'open', .03, 0, 50., 1e-6)] = res(7, 1)
    assert not ic.reproduction_gate(table, previous)['passed']
