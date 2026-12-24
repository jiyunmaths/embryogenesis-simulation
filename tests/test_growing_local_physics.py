"""Check the actual chemical step under the declared local split geometry."""
import json
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose

from embryo.growing_local_formation import Ensemble


def test_copied_local_split_has_a_resolved_conservative_flux_transient():
    cfg = json.loads((Path(__file__).parents[1]/'docs/growing_local_formation_protocol.json').read_text())
    N = cfg['cells']
    x = np.broadcast_to(cfg['initial_cell'], (2, N, 4)).copy()
    F = .06 + np.array([.01, .02])[:, None]*np.sin(2*np.pi*(np.arange(N)+.5)/N)
    mother = Ensemble(cfg, dict(x=x, F=F), [0, 1])
    child = mother.fork()
    q = cfg['ligand_parameters']
    source = q['basal'] + q['vsf']*x[..., 1]**q['z']/(q['Kaf']**q['z']+x[..., 1]**q['z'])
    reaction = source-q['kdf']*F
    parent_flow = cfg['diffusivity']*(np.roll(F, -1, axis=-1)+np.roll(F, 1, axis=-1)-2*F)
    dt = .000625
    mother.step(dt, np.zeros((2, N, 3)), False)
    child.step(dt, np.zeros((2, 2*N, 3)), False)
    family_F = (child.F.reshape(2, N, 2)*np.array([.45, .55])).sum(-1)
    # Copied, piecewise-constant prolongation doubles inter-mother face fluxes
    # before intra-mother gradients develop. It must not be mistaken for an
    # exact lift of the unrefined local trajectory.
    assert_allclose(mother.F, F+dt*(reaction+parent_flow), atol=1e-16, rtol=0)
    assert_allclose(family_F, F+dt*(reaction+2*parent_flow), atol=1e-16, rtol=0)
    assert np.max(abs(family_F-mother.F)) > 1e-8
    assert_allclose((child.F*child.V).sum(-1), mother.F.sum(-1), atol=3e-16, rtol=0)
    assert_allclose(child.P, mother.P, atol=3e-17, rtol=0)
    assert_allclose(child.D, mother.D, atol=3e-17, rtol=0)


def test_uniform_local_root_does_not_depend_on_geometry_without_fluctuations():
    cfg = json.loads((Path(__file__).parents[1]/'docs/growing_local_formation_protocol.json').read_text())
    N = cfg['cells']
    initial = dict(x=np.broadcast_to(cfg['initial_cell'], (2, N, 4)).copy(),
                   F=np.full((2, N), cfg['initial_ligand']))
    mother = Ensemble(cfg, initial, [0, 1])
    child = mother.fork()
    for _ in range(20):
        mother.step(.00125, np.zeros((2, N, 3)), False)
        child.step(.00125, np.zeros((2, 2*N, 3)), False)
    assert_allclose(child.x, np.repeat(mother.x, 2, axis=1), atol=3e-15, rtol=0)
    assert_allclose(child.F, np.repeat(mother.F, 2, axis=1), atol=3e-16, rtol=0)
    assert not child.correction.any() and not mother.correction.any()
