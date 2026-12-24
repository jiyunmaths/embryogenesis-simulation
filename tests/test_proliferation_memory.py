"""Workspace lifetime changes must preserve the declared arithmetic and schema."""
import ast
import inspect
import textwrap

import pytest
import torch

from embryo.development_gpu import DevelopmentGpu
from embryo.proliferation_gpu import ProliferationGpu
from embryo.proliferation_memory_gpu import MemoryProliferationGpu, WORKSPACE


def test_only_completed_temporary_deletion_changes_step():
    old = ast.parse(textwrap.dedent(inspect.getsource(ProliferationGpu.step)))
    new = ast.parse(textwrap.dedent(inspect.getsource(MemoryProliferationGpu.step)))
    removed = [n for n in ast.walk(new) if isinstance(n, ast.Delete)]
    assert len(removed) == 1
    assert [x.id for x in removed[0].targets] == ['tensors', 'attraction']
    new.body[0].body.remove(removed[0])
    assert ast.dump(old, include_attributes=False) == ast.dump(new, include_attributes=False)


def test_birth_equations_and_checkpoint_contents_are_inherited_unchanged():
    assert MemoryProliferationGpu._complete_division is ProliferationGpu._complete_division
    assert MemoryProliferationGpu.divide is ProliferationGpu.divide
    for method in ('checkpoint', 'restore'):
        assert inspect.getsource(getattr(MemoryProliferationGpu, method)) == inspect.getsource(getattr(ProliferationGpu, method))
    assert MemoryProliferationGpu.numerical_backend != ProliferationGpu.numerical_backend


def test_all_replaceable_workspaces_released_before_reallocation(monkeypatch):
    sim = MemoryProliferationGpu.__new__(MemoryProliferationGpu)
    for name in WORKSPACE:
        setattr(sim, name, object())
    sim.phi = sentinel = object()
    events = []
    def empty():
        assert all(not hasattr(sim, name) for name in WORKSPACE)
        events.append('cache')
    def allocate(obj):
        assert obj is sim and obj.phi is sentinel
        assert events == ['cache']
        events.append('allocate')
    monkeypatch.setattr(torch.cuda, 'empty_cache', empty)
    monkeypatch.setattr(DevelopmentGpu, '_allocate', allocate)
    sim._allocate()
    assert events == ['cache', 'allocate']


def test_legacy_import_is_explicit_and_validates_the_parent(monkeypatch):
    sim = ProliferationGpu.__new__(ProliferationGpu)
    calls = []
    def restore(cls, path, device):
        calls.append((cls, path, device))
        return sim
    monkeypatch.setattr(ProliferationGpu, 'restore', classmethod(restore))
    result = MemoryProliferationGpu.import_legacy('source.npz', 'cuda:0')
    assert result is sim and type(result) is MemoryProliferationGpu
    assert calls == [(ProliferationGpu, 'source.npz', 'cuda:0')]


def test_new_restore_rejects_legacy_without_explicit_import(tmp_path):
    import numpy as np
    path = tmp_path/'v1.npz'
    np.savez(path, numerical_backend=ProliferationGpu.numerical_backend)
    with pytest.raises(ValueError, match='checkpoint required'):
        MemoryProliferationGpu.restore(path)
