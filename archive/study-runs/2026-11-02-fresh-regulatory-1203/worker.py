"""Reuse the qualified memory-bounded independent amount worker unchanged."""
import importlib.util
from run import OLD

spec = importlib.util.spec_from_file_location('reserved_history_reference', OLD/'worker.py')
W = importlib.util.module_from_spec(spec); spec.loader.exec_module(W)
solve = W.solve
