"""A body that closes in the water step: the movement step must not follow the graph's stale reference to it."""
from types import SimpleNamespace

import numpy as np

from embryo import live_cavity as lc
from embryo import pocket_body as pb


def test_move_ignores_a_closed_body_still_named_by_the_graph(monkeypatch):
    n = 4
    seen = {}

    def parent(self, sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume):
        seen.update(contact=contact, fluid=fluid)
        p = lambda w, c: np.ones_like(w)
        _ = rho[contact.cells].mean(axis=1)                     # the lookup that failed in commitment-memory-v1
        force = np.zeros((n, 3))
        np.add.at(force, contact.cells[:, 0], -fluid[:, :1]*contact.normals)
        return 'moved'

    monkeypatch.setattr(lc.LiveCavity, 'move', parent)
    model = pb.BodyCavity(lc.LiveCavityParams.lens(dt=.5, end=1., body_fraction=.8))
    assert model.nb == 0
    names = [f'c{i}' for i in range(n)]
    pairs = [(names[0], names[1]), (names[1], pb.body_name(0)), (names[2], names[3])]
    assert pb.is_body(pairs[1][1])
    contact = SimpleNamespace(pairs=pairs, cells=np.array([[0, 1], [1, n], [2, 3]]), normals=np.eye(3))
    fluid = np.array([[.2, 0.], [0., 0.], [.1, 0.]])
    out = model.move(np.zeros((n, 3)), np.ones(n), {}, np.eye(3), np.zeros((3, 3)), contact, fluid, np.zeros(n), np.zeros(n), .5, 1.)
    assert out == 'moved'
    assert seen['contact'].cells.tolist() == [[0, 1], [2, 3]] and seen['contact'].pairs == [pairs[0], pairs[2]]
    assert seen['fluid'].tolist() == [[.2, 0.], [.1, 0.]]
    assert np.array_equal(seen['contact'].normals, np.eye(3)[[0, 2]])
    # a graph without bodies is passed through untouched
    plain = SimpleNamespace(pairs=[pairs[0], pairs[2]], cells=np.array([[0, 1], [2, 3]]), normals=np.eye(3)[:2])
    model.move(np.zeros((n, 3)), np.ones(n), {}, np.eye(3), np.zeros((3, 3)), plain, fluid[[0, 2]], np.zeros(n), np.zeros(n), .5, 1.)
    assert seen['contact'] is plain
