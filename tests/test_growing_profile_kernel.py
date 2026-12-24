"""Additional physical-contract checks independent of the summary workflow."""
import copy
import json
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose

from embryo.growing_profile_formation import Ensemble


def preparation():
    cfg = json.loads((Path(__file__).parents[1] / "docs/growing_profile_formation_protocol.json").read_text())
    cfg = copy.deepcopy(cfg)
    cfg.update(cells=4, populations=2)
    initial = dict(x=np.broadcast_to(cfg["initial_cell"], (2, 4, 4)).copy(),
                   F=np.full((2, 4), cfg["initial_ligand"]))
    return cfg, initial


def test_finite_pool_uses_capacity_weighted_preupdate_secretion():
    cfg, initial = preparation()
    system = Ensemble(cfg, initial, [0, 1]).fork()
    # Different daughter states make a count mean physically distinguishable
    # from the required amount source, without changing the declared capacities.
    system.x[:, ::2, 1] = .2
    system.x[:, 1::2, 1] = 3.0
    old_x, old_f = system.x.copy(), system.F.copy()
    p = cfg["ligand_parameters"]
    n = old_x[..., 1]
    q = p["basal"] + p["vsf"] * n ** p["z"] / (p["Kaf"] ** p["z"] + n ** p["z"])
    source = (q * system.V).sum(-1)
    amount = (old_f * system.V).sum(-1)
    dt = .001
    system.step(dt, np.zeros((2, 8, 3)), False)
    assert_allclose(system.F, old_f + dt * (source[:, None] / 4 - p["kdf"] * old_f), atol=1e-16, rtol=0)
    assert_allclose(system.P, dt * source, atol=1e-16, rtol=0)
    assert_allclose(system.D, dt * p["kdf"] * amount, atol=1e-16, rtol=0)
    assert_allclose((system.F * system.V).sum(-1), amount + system.P - system.D, atol=1e-16, rtol=0)


def test_production_bounds_are_scales_and_do_not_clip_gnr():
    cfg, initial = preparation()
    system = Ensemble(cfg, initial, [0, 1]).fork()
    system.x[..., :3] = 2 * system.B[:3]
    system.step(1e-6, np.zeros((2, 8, 3)), False)
    assert (system.x[..., :3] > system.B[:3]).all()
    assert (system.upper_hits[..., :3] == 8).all()
    assert not system.hits.any()
    assert not system.correction.any()


def test_shared_pool_is_within_preparation_and_fork_is_independent():
    cfg, initial = preparation()
    mother = Ensemble(cfg, initial, [0, 1])
    child = mother.fork()
    child.x[1, :, 1] = 4.0
    child.step(.001, np.zeros((2, 8, 3)), False)
    reference = Ensemble(cfg, initial, [0]).fork()
    reference.step(.001, np.zeros((1, 8, 3)), False)
    assert np.array_equal(reference.x[0], child.x[0])
    assert np.array_equal(reference.F[0], child.F[0])
    assert not np.array_equal(child.F[0], child.F[1])
    assert np.array_equal(mother.x, initial["x"])
    assert not mother.P.any() and not mother.D.any()
