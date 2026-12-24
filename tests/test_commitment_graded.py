"""Graded commitment: per-cell reading gain, per-cell memory times, and the lock on NANOG-high cells."""
import numpy as np

from embryo import live_cavity as lc
from embryo import pocket_body as pb
from tests.test_commitment_memory import network


def test_per_cell_gain_and_jacobian():
    rng = np.random.default_rng(11)
    n = 5
    net = network(n, rng)
    y = net.amounts(np.r_[rng.uniform(.2, 1., 2*n), rng.uniform(2., 5., n)])
    net.gain, net.offset = 1., 0.
    plain = net.rhs(y)
    net.gain, net.offset = np.array([1., 0., .5, 1., 1.]), np.array([0., 0., 0., 2., 0.])
    f = net.rhs(y)
    assert np.array_equal(f[2*n:], plain[2*n:])                     # ligand is untouched by what cells read
    changed = ~np.isclose(f[:2*n].reshape(2, n), plain[:2*n].reshape(2, n)).all(axis=0)
    assert changed.tolist() == [False, True, True, True, False]
    num = np.zeros((len(y), len(y)))
    for k in range(len(y)):
        h = 1e-6*max(abs(y[k]), 1e-3)
        up, dn = y.copy(), y.copy(); up[k] += h; dn[k] -= h
        num[:, k] = (net.rhs(up)-net.rhs(dn))/(2*h)
    assert np.allclose(net.jacobian(y), num, rtol=2e-5, atol=2e-6)


def test_deviate_is_fixed_by_seed_and_address():
    a = pb.BodyCavity(lc.LiveCavityParams.lens(seed=1316, dt=.5, end=1., body_fraction=.8))
    b = pb.BodyCavity(lc.LiveCavityParams.lens(seed=1316, dt=.5, end=1., body_fraction=.8))
    c = pb.BodyCavity(lc.LiveCavityParams.lens(seed=1317, dt=.5, end=1., body_fraction=.8))
    assert a.commit_deviate('0101') == b.commit_deviate('0101') != c.commit_deviate('0101')
    assert a.commit_deviate('0101') != a.commit_deviate('0100')
    z = np.array([a.commit_deviate(format(i, '012b')) for i in range(4000)])
    assert abs(z.mean()) < .06 and abs(z.std()-1.) < .05


def test_model_runs_with_spread_and_lock_and_is_unchanged_with_both_off():
    kw = dict(dt=.5, end=4., body_fraction=.8, cavity_ligand='compartment', cavity_ligand_decay=0., commit_strength=3.)
    ref = pb.BodyCavity(lc.LiveCavityParams.lens(**kw)); ref.run()
    same = pb.BodyCavity(lc.LiveCavityParams.lens(commit_spread=0., commit_lock_nanog=0., **kw)); same.run()
    assert ref.commit_trace == same.commit_trace and all('nanog' not in r for r in ref.commit_trace)
    on = pb.BodyCavity(lc.LiveCavityParams.lens(commit_spread=1.5, commit_lock_nanog=7., **kw))
    result = on.run()
    assert len(on.commit_trace) == len(result['snapshots'])
    last = on.commit_trace[-1]
    assert len(last['memory']) == len(last['nanog']) == len(result['snapshots'][-1]['labels'])
    assert all(0. <= x <= 1. for x in last['memory']+last['nanog'])
    assert ref.commit_trace[-1]['memory'] != last['memory']        # per-cell times differ from the common one
