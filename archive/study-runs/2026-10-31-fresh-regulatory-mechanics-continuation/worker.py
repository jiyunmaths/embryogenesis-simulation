"""Use the unchanged, memory-bounded independent amount worker."""
import importlib.util
from run import OLD

spec = importlib.util.spec_from_file_location('continuation_amount_worker', OLD/'worker.py')
W = importlib.util.module_from_spec(spec); spec.loader.exec_module(W)
solve = W.solve
