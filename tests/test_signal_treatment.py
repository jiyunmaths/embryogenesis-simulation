"""Timed changes to the ligand level the genes read."""
import numpy as np

from embryo import live_cavity as lc
from embryo import pocket_body as pb


def test_treated_reading_jacobian_and_effect():
    """Gain and offset act on what the genes read and nowhere else; the Jacobian follows."""
    rng = np.random.default_rng(5)
    n, nb = 6, 1
    g = rng.uniform(.1, 1., (n+nb, n+nb)); g = np.triu(g, 1); g = g+g.T
    net = pb.RoutedNetwork(rng.uniform(.5, 1., n), rng.uniform(.05, .2, n+nb), g, np.arange(n), np.full(n, .2), np.full(n, .1),
                           np.r_[np.full(n, .5), 0.], .45)
    read = np.hstack((np.diag(np.full(n, .7)), np.full((n, 1), .3)))
    net.with_route(np.vstack((np.eye(n), np.zeros((1, n)))), read, read)
    y = net.amounts(np.r_[rng.uniform(.2, 1., 2*n), rng.uniform(2., 5., n+nb)])
    plain = net.rhs(y)
    for gain, offset in ((0., 0.), (.5, 0.), (1., 3.)):
        net.gain, net.offset = gain, offset
        f = net.rhs(y)
        assert np.array_equal(f[2*n:], plain[2*n:])            # transport, uptake and secretion untouched
        assert not np.allclose(f[:2*n], plain[:2*n])
        num = np.zeros((len(y), len(y)))
        for k in range(len(y)):
            h = 1e-6*max(abs(y[k]), 1e-3)
            up, dn = y.copy(), y.copy(); up[k] += h; dn[k] -= h
            num[:, k] = (net.rhs(up)-net.rhs(dn))/(2*h)
        assert np.allclose(net.jacobian(y), num, rtol=2e-5, atol=2e-6)
    net.gain = 0.
    assert np.allclose(net.jacobian(y)[:2*n, 2*n:], 0.)        # blocked cells do not respond to ligand


def test_treatment_windows():
    model = pb.BodyCavity(lc.LiveCavityParams.lens(body_fraction=.8, signal_treatment=((8., 10., 0., 0.), (12., 13., 1., 3.))))
    assert model.treatment(7.875) is None and model.treatment(8.) == (0., 0.) and model.treatment(9.875) == (0., 0.)
    assert model.treatment(10.) is None and model.treatment(12.5) == (1., 3.) and model.treatment(13.) is None
