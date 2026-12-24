"""Portable snapshot export retains producer validation without GPU adapters."""
from copy import deepcopy
import importlib.abc
import json
import sys

import numpy as np
import pytest

from embryo.regulatory_context import export_checkpoint
from embryo.regulatory_export_provenance import (
    expected_export_provenance, registry_sha256, validate_export_provenance,
)


BACKENDS = ('whole-generation-regulatory-v1', 'whole-generation-regulatory-memory-v2')


def checkpoint_payload(backend=BACKENDS[0]):
    """A complete, quiet two-cell state; no mechanics or integration required."""
    volumes = np.array([1., 2.])
    amounts = np.array([[[2., 8.], [.7, .1], [3., 6.]]])
    correction = np.zeros_like(amounts)
    correction[0, 0, 0] = np.spacing(amounts[0, 0, 0])
    config = dict(eta=.1, theta=.5, alpha=10., K=.9, tau_g=.1, tau_f=.1,
                  length_squared=.4)
    metadata = dict(schema=1, time=1., ids=[10, 11], config=config, events=[],
                    statistics=dict(max_budget_error=0., max_event_error=0.,
                                    max_birth_log=0., max_volume_adjustment=0.,
                                    max_substeps=0))
    data = dict(numerical_backend=np.array(backend),
                backend_provenance=np.array(json.dumps(expected_export_provenance(backend))),
                metadata=np.array(json.dumps(dict(time=1., divisions={}))),
                ids=np.array([10, 11], dtype=np.int64),
                addresses=np.array(json.dumps({'10': '0', '11': '1'})),
                reg_metadata=np.array(json.dumps(metadata)), reg_v=volumes,
                reg_g=np.array([[0., .02], [.02, 0.]]),
                reg_q=.1*volumes, reg_u=.05*volumes,
                reg_initial_ligand=np.array([9.]))
    for parts in (1, 2):
        data[f'reg_amounts_{parts}'] = amounts.copy()
        data[f'reg_corrections_{parts}'] = correction.copy()
        data[f'reg_budgets_{parts}'] = np.zeros((1, 3))
        data[f'reg_budget_corrections_{parts}'] = np.zeros((1, 3))
    return data


@pytest.mark.parametrize('backend', BACKENDS)
def test_complete_cpu_export_preserves_compensated_values_without_legacy_imports(tmp_path, backend):
    class NoLegacyAdapters(importlib.abc.MetaPathFinder):
        def find_spec(self, fullname, path=None, target=None):
            if fullname in {'embryo.proliferation_gpu', 'embryo.proliferation_memory_gpu',
                            'embryo.fresh_regulatory_gpu'}:
                raise AssertionError('CPU export imported a historical GPU adapter')
    finder = NoLegacyAdapters()
    sys.meta_path.insert(0, finder)
    try:
        data = checkpoint_payload(backend)
        path = tmp_path/'source.npz'
        np.savez(path, **data)
        result = export_checkpoint(path)
    finally:
        sys.meta_path.remove(finder)
    assert result['backend'] == backend
    assert result['source'] == str(path.resolve())
    assert result['ids'] == [10, 11] and result['addresses'] == ['0', '1']
    assert result['time'] == 1.
    assert result['amounts'][0][0] == 2.-np.spacing(2.)
    assert result['raw_amounts'][0][0] == 2.
    assert result['correction'][0][0] == np.spacing(2.)
    assert result['source_budget'] == result['source_budget_correction'] == [0., 0., 0.]
    assert result['source_initial_ligand'] == 9.
    np.testing.assert_array_equal(result['volumes'], data['reg_v'])
    np.testing.assert_array_equal(result['conductance'], data['reg_g'])
    np.testing.assert_array_equal(result['secretion'], data['reg_q'])
    np.testing.assert_array_equal(result['uptake'], data['reg_u'])


@pytest.mark.parametrize('backend', BACKENDS)
def test_every_nested_producer_field_remains_mandatory(backend):
    expected = expected_export_provenance(backend)
    validate_export_provenance(backend, expected)

    def leaves(value, path=()):
        if isinstance(value, dict):
            return [p for key, v in value.items() for p in leaves(v, path+(key,))]
        if isinstance(value, list):
            return [p for key, v in enumerate(value) for p in leaves(v, path+(key,))]
        return [path]

    for path in leaves(expected):
        modified = deepcopy(expected)
        parent = modified
        for key in path[:-1]:
            parent = parent[key]
        parent[path[-1]] += '-modified'
        with pytest.raises(ValueError, match='backend/provenance'):
            validate_export_provenance(backend, modified)
    modified = deepcopy(expected)
    modified['unregistered'] = 'extra fields cannot self-register'
    with pytest.raises(ValueError, match='backend/provenance'):
        validate_export_provenance(backend, modified)


def test_unknown_versions_and_mutable_copies_cannot_modify_allowlist(tmp_path):
    original = expected_export_provenance(BACKENDS[0])
    changed = expected_export_provenance(BACKENDS[0])
    changed['fresh']['files'].clear()
    assert expected_export_provenance(BACKENDS[0]) == original
    for backend in ('unknown', 'whole-generation-regulatory-v2', None):
        with pytest.raises(ValueError, match='backend/provenance'):
            validate_export_provenance(backend, original)
    path = tmp_path/'diagnostic.npz'
    np.savez(path, numerical_backend='unqualified-diagnostic')
    with pytest.raises(ValueError, match='backend/provenance'):
        export_checkpoint(path)


@pytest.mark.parametrize('corruption', ('producer', 'missing_producer', 'clock', 'ids',
                                       'division', 'budget', 'correction', 'graph', 'dtype'))
def test_export_still_rejects_invalid_complete_state(tmp_path, corruption):
    data = checkpoint_payload()
    if corruption == 'producer':
        record = json.loads(str(data['backend_provenance']))
        record['fresh']['spatial']['binary_sha256'] = '0'*64
        data['backend_provenance'] = np.array(json.dumps(record))
    elif corruption == 'missing_producer':
        del data['backend_provenance']
    elif corruption in ('clock', 'division'):
        m = json.loads(str(data['metadata']))
        m['time' if corruption == 'clock' else 'divisions'] = 2. if corruption == 'clock' else {'10': {}}
        data['metadata'] = np.array(json.dumps(m))
    elif corruption == 'ids':
        data['ids'] = np.array([11, 10])
    elif corruption == 'budget':
        data['reg_initial_ligand'] *= 2
    elif corruption == 'correction':
        data['reg_corrections_2'][0, 0, 0] = 1.
    elif corruption == 'graph':
        data['reg_g'][0, 1] *= 2
    elif corruption == 'dtype':
        data['reg_v'] = data['reg_v'].astype(np.float32)
    path = tmp_path/'corrupt.npz'
    np.savez(path, **data)
    with pytest.raises(ValueError):
        export_checkpoint(path)


def test_registry_has_the_reviewed_complete_producer_fingerprint():
    assert registry_sha256() == '08773b1643f7f0289016b681c601e24b2538ee7f982abd322ab45cb5a00278d0'
