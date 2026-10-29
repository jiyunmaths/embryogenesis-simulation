import copy
import os
from types import SimpleNamespace

import numpy as np
import pytest
import torch

from embryo.model import Config
from embryo.inheritance_gpu import validate_host, spatial_force
from embryo.inheritance_assays import (ancestry, ancestor_means, compare_histories,
                                      inheritance_metrics, configure, frozen_control)


def observation(ids, parents, family, values, volumes, time=0.):
    n = len(ids)
    return dict(time=time, elapsed=time, ids=ids, parents=parents, ancestry=family,
                chemistry=[values, [1.]*n], volumes=volumes,
                polarity=np.zeros((n, 3)).tolist(), delta=np.zeros((n, n)).tolist())


def test_ancestry_uses_parent_and_daughter_side_not_completion_order():
    events = [dict(parent=10, children=[30, 31]), dict(parent=11, children=[32, 33])]
    assert ancestry([32, 30, 33, 31], [11, 10, 11, 10], [10, 11], events) == [(11, 0), (10, 0), (11, 1), (10, 1)]
    with pytest.raises(ValueError, match='extra generation'):
        ancestry([40], [30], [10, 11], events)


def test_ancestor_comparison_preserves_amount_weighting_across_abscission():
    before = observation([10, 11], [0, 0], [(10, -1), (11, -1)], [2., 1.], [1., 1.])
    after = observation([11, 30, 31], [0, 10, 10], [(11, -1), (10, 0), (10, 1)], [1., 1., 3.], [1., .5, .5])
    np.testing.assert_allclose(ancestor_means(after, [10, 11]), [[2., 1.], [1., 1.]])
    error, missing = compare_histories([before], [after], [10, 11])
    assert error['ancestor_chemical_log_max'] == 0
    assert error['whole_amount_relative_max'] == 0
    assert error['unmatched_observations_max'] == 1 and missing == [0.]


def test_pairing_reorders_fields_by_ancestry():
    a = observation([30, 31], [10, 10], [(10, 0), (10, 1)], [1., 3.], [.25, .75])
    b = observation([70, 71], [10, 10], [(10, 1), (10, 0)], [3., 1.], [.75, .25])
    e, missing = compare_histories([a], [b], [10])
    assert all(value == 0 for value in e.values()) and not missing


def test_configuration_only_reschedules_original_generation():
    h = SimpleNamespace(config=Config(grid=120, dt=.001875, feedback=False, differentiation=False),
                        time=258., ids=np.arange(15, 31), due=np.zeros(16),
                        activator=np.linspace(.01, 2., 16), chemical_correction=np.ones((2, 16))*1e-18)
    original = h.activator.copy(); correction = h.chemical_correction.copy()
    c = dict(origin=258., duration=60., interval=.3, first_division=.3, division_spacing=.15)
    configure(h, dict(dt=.0009375, noise=0.), c)
    np.testing.assert_allclose(h.due, 258.3+.15*np.arange(16), atol=1e-12)
    assert h.config.max_cells == 32 and h.step_number == 275200
    np.testing.assert_array_equal(h.activator, original)
    np.testing.assert_array_equal(h.chemical_correction, correction)
    configure(h, dict(dt=.0009375, noise=None), c)
    assert h.config.max_cells == 16 and np.isinf(h.due).all()


def test_pilot_cannot_enable_feedback_or_a_third_generation():
    host = SimpleNamespace(ids=np.arange(32), config=Config(max_cells=32, feedback=False, differentiation=False),
                           divisions={}, fate=np.zeros(32))
    validate_host(host)
    host.config.feedback = True
    with pytest.raises(ValueError, match='feedback-off'):
        validate_host(host)
    host.config.feedback = False; host.config.max_cells = 64
    with pytest.raises(ValueError, match='16-to-32'):
        validate_host(host)


def test_persistent_population_contrast_does_not_imply_maternal_retention():
    p = dict(mother_ids=[10, 11], source_chemistry=[[.1, 10.], [1., 1.]],
             config=dict(duration=60., late_window=12., deadbands=[.05, .1, .2],
                         permutations=99, permutation_seed=1))
    h = observation([30, 31, 32, 33], [10, 10, 11, 11], [(10, 0), (10, 1), (11, 0), (11, 1)],
                    [10., 10., .1, .1], [1.]*4, 60.)
    metrics = inheritance_metrics([h], [], p)
    assert metrics['late_log_contrast_mean'] > 1
    assert metrics['deadbands']['0.1']['retention_fraction'] == 0
    unresolved = copy.deepcopy(h); unresolved['chemistry'][0] = [1.]*4
    m = inheritance_metrics([unresolved], [], p)['deadbands']['0.1']
    assert m['unresolved_descendants'] == 4 and m['retention_fraction'] == 0


def test_frozen_control_is_not_a_clamped_reservoir():
    h = observation([1, 2], [0, 0], [(0, 0), (0, 1)], [1.01, .99], [1., 1.], .3)
    h['delta'] = [[-1., 1.], [1., -1.]]
    p = dict(config=dict(cleavage_deadline=.3, duration=.6, interval=.15, origin=0.))
    out, checks = frozen_control([h], p)
    assert checks['solver_log_error'] < 1e-5
    assert out[-1]['chemistry'][0] != h['chemistry'][0]
    assert out[-1]['chemistry'][1] != h['chemistry'][1]
    assert out[-1]['volumes'] == h['volumes']


@pytest.mark.skipif(os.environ.get('EMBRYO_CUDA_TESTS') != '1', reason='Explicit CUDA opt-in required')
@pytest.mark.parametrize('count', [17, 32])
def test_optimized_count_generic_force_matches_original(count):
    from embryo.gpu_precision_control import force
    torch.set_num_threads(1)
    gen = torch.Generator(device='cuda').manual_seed(713)
    n = 12; shape = (count, n, n, n); device = 'cuda:0'
    p = torch.rand(shape, generator=gen, device=device)
    arrays = [p, torch.rand(shape, generator=gen, device=device),
              torch.rand(shape, dtype=torch.float64, generator=gen, device=device),
              torch.rand((count, 3), dtype=torch.float64, generator=gen, device=device),
              torch.zeros((count, 3), dtype=torch.float64, device=device),
              torch.ones(count, dtype=torch.float64, device=device),
              torch.zeros(count, dtype=torch.float64, device=device),
              torch.empty(shape, dtype=torch.float64, device=device), torch.empty_like(p),
              torch.zeros(2, dtype=torch.int32, device=device),
              torch.full(shape, 1e-10, dtype=torch.float64, device=device),
              torch.zeros(2, dtype=torch.int32, device=device)]
    original = [x.clone() for x in arrays]
    scalars = (count, n, 1, .1, .6, .085, 0., 3., .0001)
    spatial_force(arrays, scalars); force(original, scalars)
    assert float(abs(arrays[8].double()+arrays[10]-original[8].double()-original[10]).max()) < 1e-12
    assert torch.equal(arrays[9], original[9])
