import ast
import importlib.util
from pathlib import Path


def load():
    path = Path('archive/study-reviews/2026-10-26-moving-contact-law/reporting_recovery.py')
    spec = importlib.util.spec_from_file_location('contact_reporting_recovery', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_only_audit_accumulator_initialization_changes():
    import inspect
    r = load()
    before = inspect.getsource(r.original.run_path)
    after = r.adapted_source()
    assert after.replace(r.NEW, r.OLD) == before
    # Every physical step, threshold and saved outcome remains byte-identical.
    assert ast.dump(ast.parse(after.replace(r.NEW, r.OLD))) == ast.dump(ast.parse(before))


def test_complete_developmental_audit_is_reported():
    r = load(); namespace = {}
    exec(r.NEW, namespace)
    maxima = namespace['maxima']
    audit = dict(max_volume_error=.001, min_radius=8., max_clipping=0.,
                 dilution_amount_error=1e-15, volume_projection_max=0.)
    for name, value in audit.items():
        maxima[name] = min(maxima[name], value) if name == 'min_radius' else max(maxima[name], value)
    assert maxima == audit
    assert callable(r.corrected_runner())
