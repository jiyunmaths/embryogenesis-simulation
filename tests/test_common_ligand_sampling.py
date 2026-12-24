import numpy as np
import pytest
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context

from embryo.common_ligand_sampling import canonical_samples, worker
from test_common_ligand import fixture


def test_canonical_queries_only_change_original_observation_columns():
    coarse = np.linspace(0., 1., 5); dense = np.linspace(0., 1., 33)
    def interpolation(t):
        # Emulate one-bit matrix-width-dependent rounding in a budget channel.
        return np.array([1+t, np.full(len(t), 2.)+ (np.spacing(2.) if len(t)>5 else 0.)])
    values, error = canonical_samples(interpolation, dense, coarse)
    np.testing.assert_array_equal(values[:, ::8], interpolation(coarse))
    other = np.arange(len(dense)) % 8 != 0
    np.testing.assert_array_equal(values[:, other], interpolation(dense)[:, other])
    assert 0 < error < 1e-13
    with pytest.raises(ValueError, match='roundoff'):
        canonical_samples(lambda t: np.ones((2, len(t)))*(1 if len(t)==5 else 1.001), dense, coarse)


def test_spawned_recovery_keeps_original_exactness_and_scientific_gates(tmp_path):
    job, _ = fixture(tmp_path)
    with ProcessPoolExecutor(1, mp_context=get_context('spawn')) as pool:
        result = pool.submit(worker, (str(tmp_path), job)).result(timeout=60)
    assert result['passed'] and result['source_exact']
    assert len(result['canonical_sampling']) == 4
    assert max(r['relative_roundoff'] for r in result['canonical_sampling']) < 1e-13
