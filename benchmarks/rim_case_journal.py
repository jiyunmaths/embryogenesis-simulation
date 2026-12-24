"""Atomic, diagnostic checkpoints for one moving-cap mechanics path.

This journal does not resume a calculation. In particular, an accepted but
not yet audited frame must never be interpreted as an audited state. A killed
process leaves its latest committed manifest marked ``running``. Scientific
success requires an explicit terminal finish with all gates true.
"""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import re
import traceback
import uuid

import numpy as np


def _clean(value):
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, dict):
        return {str(k): _clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_clean(v) for v in value]
    return value


def _sync_directory(directory):
    fd = os.open(directory, os.O_RDONLY | getattr(os, 'O_DIRECTORY', 0))
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def _atomic_write(path, writer):
    """Write and fsync a temporary file beside its destination, then rename."""
    tmp = path.parent / ('.' + path.name + '.' + uuid.uuid4().hex + '.tmp')
    try:
        with tmp.open('xb') as file:
            writer(file)
            file.flush()
            os.fsync(file.fileno())
        os.replace(tmp, path)
        _sync_directory(path.parent)
    finally:
        tmp.unlink(missing_ok=True)


class DurableCase:
    """Journal the last recorded snapshot and outcome, never auto-resume.

    ``checkpoint`` arrays should include states, clocks, faces, and targets.
    ``metadata`` should include the case parameters and source/protocol pins.
    The progress object may contain records and audits; it must be JSON-safe
    and finite. Each immutable snapshot has a hash in the manifest.
    """

    def __init__(self, out, name, metadata=None):
        if not re.fullmatch(r'[A-Za-z0-9_.-]+', name) or name in ('.', '..'):
            raise ValueError('name must be a simple nonempty file name')
        self.out = Path(out)
        self.name = name
        self.manifest = self.out / (name + '.journal.json')
        self.reservation = self.out / (name + '.journal.lock')
        self.phase = 'initialization'
        self.data = {'schema': 1, 'case_id': name, 'attempt_id': uuid.uuid4().hex,
                     'status': 'running', 'phase': self.phase,
                     'metadata': _clean(metadata or {}), 'checkpoint': None,
                     'progress': {}, 'gates': None, 'error': None}
        self.sequence = 0
        self.finished = False

    def _write_manifest(self):
        raw = (json.dumps(_clean(self.data), sort_keys=True, indent=2,
                          allow_nan=False) + '\n').encode()
        _atomic_write(self.manifest, lambda f: f.write(raw))

    def __enter__(self):
        # An immutable reservation prevents accidental reuse of a completed or
        # interrupted case, including by simultaneous worker processes.
        self.out.mkdir(parents=True, exist_ok=True)
        with self.reservation.open('xb') as f:
            f.write((self.data['attempt_id'] + '\n').encode())
            f.flush()
            os.fsync(f.fileno())
        _sync_directory(self.out)
        self._write_manifest()
        return self

    def mark(self, phase):
        if self.finished:
            raise RuntimeError('case is already finished')
        self.phase = str(phase)
        self.data['phase'] = self.phase
        self._write_manifest()

    def checkpoint(self, phase, *, arrays, progress):
        if self.finished:
            raise RuntimeError('case is already finished')
        # Object arrays require pickle on read, so reject them here.
        arrays = {str(k): np.asarray(v) for k, v in arrays.items()}
        if any(a.dtype.hasobject for a in arrays.values()):
            raise ValueError('object arrays are not supported in checkpoints')
        progress = _clean(progress)
        json.dumps(progress, allow_nan=False)
        seq = self.sequence + 1
        path = self.out / f'{self.name}.checkpoint-{seq:05d}.npz'
        _atomic_write(path, lambda f: np.savez_compressed(f, **arrays))
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        self.phase = str(phase)
        self.data.update(phase=self.phase, progress=progress,
                         checkpoint={'sequence': seq, 'file': path.name,
                                     'sha256': digest, 'phase': self.phase})
        self._write_manifest()
        self.sequence = seq

    def finish(self, *, gates, progress=None):
        if self.finished:
            raise RuntimeError('case is already finished')
        if not gates or any(not isinstance(v, (bool, np.bool_)) for v in gates.values()):
            raise ValueError('finish requires a nonempty set of Boolean gates')
        if self.data['checkpoint'] is None or self.data['checkpoint']['phase'] != 'audited':
            raise ValueError('finish requires a final audited checkpoint')
        self.data.update(status='completed' if all(gates.values()) else 'failed',
                         phase='finished', gates=_clean(gates))
        if progress is not None:
            self.data['progress'] = _clean(progress)
        self._write_manifest()
        self.phase = 'finished'
        self.finished = True

    def __exit__(self, exc_type, exc, tb):
        if exc is None and self.finished:
            return False
        if exc is None:
            exc = RuntimeError('case exited without explicit terminal gates')
            exc_type, tb = type(exc), exc.__traceback__
        self.data.update(status='failed', phase=self.phase,
                         error={'type': exc_type.__name__, 'message': str(exc),
                                'traceback': ''.join(traceback.format_exception(exc_type, exc, tb))})
        try:
            self._write_manifest()
        except Exception as journal_error:
            if hasattr(exc, 'add_note'):
                exc.add_note('Could not write failure manifest: ' + repr(journal_error))
        if tb is None:
            raise exc
        return False


def read_verified_checkpoint(manifest_path):
    """Read and hash-check the latest diagnostic snapshot, without resuming it.

    Callers must inspect the manifest's case status and checkpoint phase. An
    ``accepted_unaudited`` state is not an audited or qualified state.
    """
    manifest_path = Path(manifest_path)
    data = json.loads(manifest_path.read_text())
    checkpoint = data.get('checkpoint')
    if not checkpoint:
        raise ValueError('manifest has no committed checkpoint')
    name = checkpoint['file']
    if Path(name).name != name or not name.endswith('.npz'):
        raise ValueError('invalid checkpoint file name')
    path = manifest_path.parent / name
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != checkpoint['sha256']:
        raise ValueError('checkpoint hash mismatch')
    with np.load(path, allow_pickle=False) as file:
        arrays = {name: file[name] for name in file.files}
    return data, arrays
