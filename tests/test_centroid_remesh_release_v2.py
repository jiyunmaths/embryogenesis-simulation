"""Regression for retaining an applied remap through near-release refinement."""
from pathlib import Path

import numpy as np
import pytest

from benchmarks.centroid_remesh_release_v2 import CentroidPath, PlanarPatchRemesher, remap_state
from embryo import release_triage as rt
from embryo.interface_remesh import triangle_quality


SAVED = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/'
             'centroid-remesh-release-v1/F4/F4_dt1024.npz')


@pytest.mark.skipif(not SAVED.is_file(), reason='requires saved v1 audit snapshot')
def test_refinement_preserves_applied_remap_on_saved_near_release_state():
    with np.load(SAVED, allow_pickle=False) as data:
        index = np.flatnonzero(np.isclose(data['snapshot_time'], 18.25, atol=1e-12, rtol=0))[0]
        x, t = data['snapshot_x'][index].copy(), float(data['snapshot_time'][index])
    path = CentroidPath(4)
    remesher = PlanarPatchRemesher(path.x0, path.cells, path.patch)
    info = path.solve(x, 0., t, True)
    state = dict(x=x, g=0., t=t, bonded=True, info=info, mid=info, xm=x, work=0., diss=0.)
    log = []
    remapped = remap_state(path, remesher, state, .6, log)
    assert log[-1]['applied']
    assert triangle_quality(state['x'], path.patch).min() < .6
    assert triangle_quality(remapped['x'], path.patch).min() > .7
    h = 1/1024
    trial = path.step(remapped, h)
    assert rt.classify([remapped['info']['reaction'], trial['mid']['reaction'],
                        trial['info']['reaction']], 1.) == rt.NEAR_RELEASE
    chain = remapped
    for _ in range(16):
        chain = path.step(chain, h/16)
    assert triangle_quality(chain['x'], path.patch).min() > .7
    assert chain['info']['reaction'] > 0
    stepfn = lambda st, s: (lambda end: (end, end['info']['reaction']))(path.step(st, s))
    index, reused, reactions = rt.first_sign_change(stepfn, remapped, h, 16)
    assert index is None and min(reactions) > 0
    np.testing.assert_array_equal(chain['x'], reused['x'])
    assert chain['info']['reaction'] == reused['info']['reaction']
    assert chain['work'] == reused['work'] and chain['diss'] == reused['diss']
