"""Reuse the pinned independent auditor in the new output namespace."""
import importlib.util
from run import OLD

spec = importlib.util.spec_from_file_location('pinned_mechanics_review', OLD/'review.py')
M = importlib.util.module_from_spec(spec); spec.loader.exec_module(M)
review, audit_path, clock_pair, audit_native = M.review, M.audit_path, M.clock_pair, M.audit_native
