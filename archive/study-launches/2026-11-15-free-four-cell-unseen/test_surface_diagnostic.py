import importlib.util
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pytest

path = Path(__file__).with_name('surface_diagnostic.py')
spec = importlib.util.spec_from_file_location('surface_diagnostic', path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def pair():
    faces = np.asarray([[0, 1, 2]])
    raw = {'complete': np.asarray(True), 'times': np.array([0., .25, .5]),
           'vertices': np.zeros((3, 3, 3)), 'reference_length': np.asarray(1.)}
    raw.update({f'cell_faces_{i}': faces.copy() for i in range(4)})
    return raw, {k: v.copy() for k, v in raw.items()}


def test_comparator_reads_every_frame_and_uses_prior_fixed_limits():
    a, b = pair()
    b['vertices'][1, :, 0] = .006
    b['vertices'][2, :, 0] = .001
    reader = SimpleNamespace(compare_surfaces=lambda x, y, *args, **kw: {'max_patch_rms_scaled': float(np.max(abs(x-y)))})
    reg = dict(frames=3, sample_interval=.25, prior_maximum=.005, prior_endpoint=.002)
    result = module.compare(a, b, 6, reg, reader)
    assert result['series'] == [0., .006, .001]
    assert not result['prior_maximum_comparator_met'] and result['prior_endpoint_comparator_met']


@pytest.mark.parametrize('damage', ['incomplete', 'time', 'initial', 'topology', 'length', 'nonfinite'])
def test_refuses_mismatched_or_incomplete_cases(damage):
    a, b = pair()
    if damage == 'incomplete': b['complete'] = np.asarray(False)
    if damage == 'time': b['times'][1] += .1
    if damage == 'initial': b['vertices'][0, 0, 0] = .1
    if damage == 'topology': b['cell_faces_1'][0, 0] = 2
    if damage == 'length': b['reference_length'] = np.asarray(2.)
    if damage == 'nonfinite': b['vertices'][1, 0, 0] = np.nan
    with pytest.raises(ValueError):
        module.validate_arrays(a, b, 6, {'frames': 3, 'sample_interval': .25})
