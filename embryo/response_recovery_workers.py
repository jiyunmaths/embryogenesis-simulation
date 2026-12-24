"""Importable process entry points for the preserved daughter-response study.

Only dispatch changes. Worker bodies call the original, pinned functions in
their own process; numerical equations and result files keep the original code.
"""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import importlib.util
from pathlib import Path


@lru_cache(maxsize=1)
def coordinator():
    path = Path(__file__).resolve().parents[1]/'archive/study-reviews/2026-10-29-daughter-response/run.py'
    spec = importlib.util.spec_from_file_location('preserved_daughter_response', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def reference_task(args):
    return coordinator().AUDIT.solve_job(args)


def frozen_task(args):
    return coordinator().frozen_task(args)


class ReferencePool(ProcessPoolExecutor):
    def map(self, fn, *iterables, **kwargs):
        if fn is not coordinator().AUDIT.solve_job:
            raise ValueError('Only the preserved reference task may use this adapter')
        return super().map(reference_task, *iterables, **kwargs)


class FrozenPool(ProcessPoolExecutor):
    def submit(self, fn, /, *args, **kwargs):
        if fn is not coordinator().frozen_task:
            raise ValueError('Only the preserved frozen task may use this adapter')
        return super().submit(frozen_task, *args, **kwargs)


def install():
    run = coordinator()
    run.AUDIT.ProcessPoolExecutor = ReferencePool
    run.ProcessPoolExecutor = FrozenPool
    return run
