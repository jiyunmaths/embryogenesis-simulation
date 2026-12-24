"""Explicit, qualification-gated adapter around the unchanged contact worker.

The original worker still owns initialization, clocks, observations, per-step
gates, saved fields, result hashes and error handling. Only each newly created
passive object's mechanical_step is replaced in this isolated worker process.
No old module is edited and the temporary factory patch is always restored.
"""
from __future__ import annotations

import argparse
from contextlib import contextmanager
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
from pathlib import Path
import platform
import re
import sys
import traceback

import numba
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
ORIGINAL = REPO / 'archive/study-runs/2026-11-07-contact-calibration/run.py'
sys.path.insert(0, str(REPO))
from passive_numba import PassiveNumbaStepper

SCHEMA = 'passive-numba-qualification-v1'
REQUIRED_NEW_FILES = tuple(HERE/name for name in
    ('passive_numba.py', 'worker_numba.py', 'test_kernel.py', 'test_worker.py'))
_installed = False


def now():
    return datetime.now(timezone.utc).isoformat()


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def read(path):
    def invalid(value):
        raise ValueError('Nonfinite JSON constant: '+value)
    return json.loads(Path(path).read_text(), parse_constant=invalid)


def _exclusive(path, value):
    with Path(path).open('x') as stream:
        stream.write(json.dumps(value, indent=2, allow_nan=False)+'\n')


def _atomic(path, value):
    path = Path(path)
    temporary = path.with_name(path.name+'.numba-tmp')
    _exclusive(temporary, value)
    temporary.replace(path)


def load_original():
    specification = importlib.util.spec_from_file_location(
        '_unchanged_contact_calibration_worker', ORIGINAL)
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    return module


def wrapped_factory(factory, *, on_created=None, stepper_type=PassiveNumbaStepper):
    """Explicit factory hook, also usable by an independent qualification driver.

    This helper itself is not authorization to write scientific cases. The CLI
    always verifies a passing, hash-pinned qualification before installing it.
    """
    def construct(spec):
        sim = factory(spec)
        stepper = stepper_type(sim)
        sim.mechanical_step = stepper.step
        if on_created is not None:
            on_created(sim, spec)
        return sim
    return construct


@contextmanager
def install(*, on_created=None):
    """Temporarily select the prototype in this process; restore on any exit."""
    global _installed
    if _installed:
        raise RuntimeError('Nested/concurrent prototype factory installation is unsupported')
    import embryo.contact_calibration_setup as setup
    original = setup.make_case
    _installed = True
    setup.make_case = wrapped_factory(original, on_created=on_created)
    try:
        yield
    finally:
        setup.make_case = original
        _installed = False


def verify_authorization(root, key, qualification_path, threads):
    root, qualification_path = Path(root).resolve(), Path(qualification_path).resolve()
    if isinstance(threads, bool) or not isinstance(threads, int) or threads < 1:
        raise ValueError('An explicit positive integer Numba thread count is required')
    if not isinstance(key, str) or re.fullmatch(r'[a-z0-9_]+', key) is None:
        raise ValueError('Invalid case key')
    qualification = read(qualification_path)
    if qualification.get('schema') != SCHEMA or qualification.get('passed') is not True:
        raise ValueError('A completed passing prototype qualification is required')
    pins = qualification.get('pinned_sha256')
    if not isinstance(pins, dict) or not pins:
        raise ValueError('Missing prototype source pins')
    for path in REQUIRED_NEW_FILES:
        if str(path) not in pins:
            raise ValueError('Required prototype source is not pinned: '+str(path))
    for name, digest in pins.items():
        if not Path(name).is_absolute() or sha(name) != digest:
            raise ValueError('Prototype qualification input changed: '+str(name))
    protocol_path = root/'protocol.json'
    if qualification.get('protocol_sha256') != sha(protocol_path):
        raise ValueError('Original protocol differs from qualified protocol')
    scope = qualification.get('scope', {})
    if key not in scope.get('keys', []) or threads not in scope.get('threads', []):
        raise ValueError('Case or thread count lies outside the qualified scope')
    protocol = read(protocol_path)
    if protocol.get('schema') != 'thin-contact-calibration-v1':
        raise ValueError('Unsupported original protocol')
    old_pins = protocol.get('pinned_sha256', {})
    if str(ORIGINAL) not in old_pins or old_pins[str(ORIGINAL)] != sha(ORIGINAL):
        raise ValueError('Original worker is not pinned by the protocol')
    if not any(job.get('key') == key for job in protocol.get('jobs', [])):
        raise ValueError('Case is absent from original protocol')
    original = load_original()
    original.verify(protocol)  # Every original pin, not only the runner hash.
    return original, protocol, qualification, dict(
        qualification_path=str(qualification_path), qualification_sha256=sha(qualification_path),
        protocol_path=str(protocol_path), protocol_sha256=sha(protocol_path),
        original_pin_count=len(old_pins), prototype_pins=dict(pins))


def run_worker(root, key, qualification_path, threads):
    root = Path(root).resolve()
    original, protocol, qualification, evidence = verify_authorization(
        root, key, qualification_path, threads)
    numba.set_num_threads(threads)
    if numba.get_num_threads() != threads:
        raise RuntimeError('Requested Numba thread count was not applied')
    output = root/'cases'/key
    if output.exists() or output.is_symlink():
        raise FileExistsError('Existing cases are never overwritten or resumed: '+str(output))
    record = dict(schema='passive-numba-case-backend-v1', state='authorized', passed=False,
        key=key, selected_backend='explicit_passive_numba_same_arithmetic_prototype',
        threads=threads, started_utc=now(), kernel_sha256=sha(HERE/'passive_numba.py'),
        worker_sha256=sha(Path(__file__)), original_worker_sha256=sha(ORIGINAL),
        runtime=dict(python=platform.python_version(), numpy=np.__version__,
                     numba=numba.__version__, threading_layer=None),
        unchanged_worker_gates=True, **evidence)
    created = []

    def on_created(sim, spec):
        if created:
            raise RuntimeError('Original worker unexpectedly constructed multiple states')
        record['state'] = 'running'
        record['spec'] = spec
        _exclusive(output/'backend.json', record)
        created.append(True)

    try:
        with install(on_created=on_created):
            result = original.worker(root, key)
        if not created or result.get('complete') is not True or result.get('passed') is not True:
            raise RuntimeError('Original worker did not complete all unchanged numerical gates')
        final_evidence = verify_authorization(root, key, qualification_path, threads)[3]
        if final_evidence['qualification_sha256'] != evidence['qualification_sha256']:
            raise ValueError('Qualification report changed during the worker run')
        record.update(state='complete', passed=True, completed_utc=now(),
                      result_sha256=sha(output/'result.json'))
        record['runtime']['threading_layer'] = numba.threading_layer()
        _atomic(output/'backend.json', record)
        return result
    except Exception:
        if output.is_dir() and not output.is_symlink():
            record.update(state='failed', passed=False, failed_utc=now(), error=traceback.format_exc())
            if (output/'backend.json').exists():
                _atomic(output/'backend.json', record)
            else:
                _exclusive(output/'backend.json', record)
            _exclusive(output/'backend_failure.json', dict(
                error=record['error'], updated_utc=now(), source_transition_failed=True))
        raise


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', required=True, type=Path)
    parser.add_argument('--key', required=True)
    parser.add_argument('--qualification', required=True, type=Path)
    parser.add_argument('--threads', required=True, type=int)
    arguments = parser.parse_args()
    run_worker(arguments.root, arguments.key, arguments.qualification, arguments.threads)

