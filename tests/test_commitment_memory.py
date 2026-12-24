"""Commitment memory: a per-cell drive the genes read downstream of any signal treatment."""
import numpy as np
from scipy.integrate import solve_ivp

from embryo import live_cavity as lc
from embryo import pocket_body as pb


def network(n, rng):
    g = rng.uniform(.1, 1., (n, n)); g = np.triu(g, 1); g = g+g.T
    net = pb.RoutedNetwork(rng.uniform(.5, 1., n), rng.uniform(.05, .2, n), g, np.arange(n), np.full(n, .2), np.full(n, .1),
                           np.full(n, .5), .45)
    return net.with_route(np.eye(n))


def test_per_cell_offset_and_jacobian():
    rng = np.random.default_rng(7)
    n = 5
    net = network(n, rng)
    y = net.amounts(np.r_[rng.uniform(.2, 1., 2*n), rng.uniform(2., 5., n)])
    plain = net.rhs(y)
    net.gain, net.offset = .5, np.array([0., 0., 3., 1., 0.])
    f = net.rhs(y)
    assert np.array_equal(f[2*n:], plain[2*n:])
    num = np.zeros((len(y), len(y)))
    for k in range(len(y)):
        h = 1e-6*max(abs(y[k]), 1e-3)
        up, dn = y.copy(), y.copy(); up[k] += h; dn[k] -= h
        num[:, k] = (net.rhs(up)-net.rhs(dn))/(2*h)
    assert np.allclose(net.jacobian(y), num, rtol=2e-5, atol=2e-6)
    net.gain, net.offset = .5, 0.
    alone = net.rhs(y)
    net.offset = np.array([0., 0., 3., 1., 0.])
    changed = ~np.isclose(net.rhs(y)[:2*n].reshape(2, n), alone[:2*n].reshape(2, n)).all(axis=0)
    assert changed.tolist() == [False, False, True, True, False]         # only cells holding memory read it


def test_full_memory_holds_gata6_under_block_and_half_does_not():
    """One blocked cell (gain 0): drive 3 keeps GATA6 high and NANOG low; drive 1.5 does not."""
    rng = np.random.default_rng(1)
    net = network(1, rng)
    start = net.amounts(np.array([.1, 3., 4.]))
    out = {}
    for drive in (3., 1.5):
        net.gain, net.offset = 0., np.array([drive])
        end = solve_ivp(lambda t, y: net.rhs(y), (0., 60.), start, method='LSODA', rtol=1e-9, atol=1e-12).y[:, -1]
        out[drive] = net.concentrations(end)[:2]
    assert out[3.][0] < .5 and out[3.][1] > 2.5
    assert out[1.5][0] > 5. and out[1.5][1] < .2


def test_model_carries_memory_through_divisions():
    kw = dict(dt=.5, end=4., body_fraction=.8, cavity_ligand='compartment', cavity_ligand_decay=0.)
    off = pb.BodyCavity(lc.LiveCavityParams.lens(**kw))
    off.run()
    assert off.commit_trace == []
    on = pb.BodyCavity(lc.LiveCavityParams.lens(commit_strength=3., commit_time=4., **kw))
    result = on.run()
    assert len(on.commit_trace) == len(result['snapshots'])
    last = on.commit_trace[-1]['memory']
    assert len(last) == result['snapshots'][-1]['n'] and all(0. <= m <= 1. for m in last)
    assert set(on.commit) == set(result['snapshots'][-1]['addresses'])
