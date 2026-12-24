"""Reuse the pinned worker, with this restart's isolated destination."""
import importlib.util
from run import OLD

spec = importlib.util.spec_from_file_location('pinned_mechanics_worker', OLD/'worker.py')
W = importlib.util.module_from_spec(spec); spec.loader.exec_module(W)
solve = W.solve
