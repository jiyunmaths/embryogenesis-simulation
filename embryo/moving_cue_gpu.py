"""Explicit finite-reservoir assay on the qualified combined mechanics kernel.

Historical checkpoints retain their declared backend and provenance. Importing
one creates a separately identified assay; only a new division schedule and the
finite extracellular reservoir are introduced. Native chemical amounts, source
ledgers, compensated corrections, mechanics, geometry history and RNG survive.
"""
import copy
import hashlib
import importlib.util
import json
from pathlib import Path
from types import FunctionType

import numpy as np
import torch

from . import proliferation_memory_gpu as original
from .moving_cue_state import (MovingCueState, pack_cue_regulation,
                               unpack_cue_regulation, CUE_ARRAYS)
from .proliferation_assays import schedule
from .proliferation_gpu import ProliferationGpu, validate_schedule
from .proliferation_memory_gpu import MemoryProliferationGpu
from .proliferation_memory_validation import fingerprint as parent_fingerprint


REPO = Path(__file__).resolve().parents[1]
BENCHMARK = REPO/'archive/benchmarks/2026-11-06-development-speed'
_spec = importlib.util.spec_from_file_location('moving_cue_registered_candidate', BENCHMARK/'candidate.py')
speed = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(speed)
Candidate = speed.Candidate
BACKEND = 'moving-finite-cue-development-v1'
ASSAY_SCHEMA = 1


def _digest(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def provenance():
    return dict(backend=BACKEND, candidate=speed.provenance(),
        files={name: _digest(Path(__file__).with_name(name)) for name in
               ('moving_cue_gpu.py', 'moving_cue_state.py', 'proliferation_memory_validation.py')},
        scope='Explicit finite evolving reservoir; inherited N/G/F, conservative births and combined mechanics')


def _source(path, device):
    with np.load(path, allow_pickle=False) as data:
        backend = str(data.get('numerical_backend', ''))
    if backend == ProliferationGpu.numerical_backend:
        sim = ProliferationGpu.restore(path, device)
    elif backend == MemoryProliferationGpu.numerical_backend:
        sim = MemoryProliferationGpu.restore(path, device)
    elif backend == Candidate.numerical_backend:
        sim = Candidate.restore(path, device)
        if sim.speed_variant != 'combined':
            raise ValueError('Only the registered combined candidate may seed this assay')
    else:
        raise ValueError('Undeclared moving-cue source checkpoint backend')
    return sim, backend


def _assay_metadata(value):
    required = {'schema', 'condition', 'origin', 'source', 'source_sha256', 'source_backend',
                'original_post_spec', 'division_due', 'validation_preserve_schedule', 'cue_case', 'cue_spec'}
    if not isinstance(value, dict) or set(value) != required or value['schema'] != ASSAY_SCHEMA:
        raise ValueError('Incomplete moving-cue assay metadata')
    if (value['condition'] not in ('no_division', 'division') or value['cue_case'] not in ('high', 'sham') or
            type(value['validation_preserve_schedule']) != bool or
            not isinstance(value['source'], str) or not isinstance(value['source_sha256'], str) or
            len(value['source_sha256']) != 64 or
            value['source_backend'] not in (ProliferationGpu.numerical_backend,
                MemoryProliferationGpu.numerical_backend, Candidate.numerical_backend) or
            not np.isfinite(value['origin']) or value['origin'] < 0):
        raise ValueError('Invalid moving-cue assay metadata')
    return value


class MovingCueGpu(Candidate):
    numerical_backend = BACKEND
    speed_variant = 'combined'

    @classmethod
    def from_source(cls, path, condition, cue_spec, case='high', device='cuda:0', *,
                    origin=24., due=None, validation_preserve_schedule=False):
        if condition not in ('no_division', 'division'):
            raise ValueError('Declare no_division or division')
        sim, source_backend = _source(path, device)
        original_post = copy.deepcopy(sim.post_spec)
        if validation_preserve_schedule:
            if condition != sim.post_spec['condition']:
                raise ValueError('A validation import must preserve its division condition')
            effective_origin = sim.time
            declared_due = copy.deepcopy(sim.post_spec['division_due'])
        else:
            if abs(sim.time-float(origin)) > 1e-12 or len(sim.ids) != 32 or sim.host.divisions:
                raise ValueError('Intact quiet 32-cell declared-entry checkpoint required')
            addresses = sorted(sim.addresses.values())
            if addresses != [format(i, '05b') for i in range(32)]:
                raise ValueError('Every five-bit starting address is required')
            declared_due = schedule(addresses, first=float(origin)+.3, spacing=.1, seed=1203064) if due is None else dict(due)
            validate_schedule(addresses, float(origin), declared_due)
            effective_origin = float(origin)
            sim.post_spec = dict(condition=condition, selected=addresses, origin=effective_origin,
                starting_addresses=addresses.copy(), source=str(Path(path).resolve()),
                source_sha256=_digest(path), division_due={a: float(declared_due[a]) for a in addresses})
            sim.host.due[:] = np.inf
            if condition == 'division':
                for i, cell in enumerate(sim.ids):
                    sim.host.due[i] = declared_due[sim.addresses[int(cell)]]
        sim.__class__ = cls
        sim.speed_variant = 'combined'
        sim.regulatory = MovingCueState.attach(sim.regulatory, cue_spec, case=case)
        sim.movingcue_assay = dict(schema=ASSAY_SCHEMA, condition=condition, origin=effective_origin,
            source=str(Path(path).resolve()), source_sha256=_digest(path), source_backend=source_backend,
            original_post_spec=original_post, division_due=declared_due,
            validation_preserve_schedule=bool(validation_preserve_schedule),
            cue_case=case, cue_spec=copy.deepcopy(sim.regulatory.cue_spec))
        sim.cue_events = []
        sim._validate_cue_adapter()
        return sim

    def _validate_cue_adapter(self):
        self.validate_capabilities()
        _assay_metadata(self.movingcue_assay)
        if (self.speed_variant != 'combined' or not isinstance(self.regulatory, MovingCueState) or
                self.movingcue_assay['cue_case'] != self.regulatory.cue_case or
                self.movingcue_assay['cue_spec'] != self.regulatory.cue_spec or
                self.movingcue_assay['condition'] != self.post_spec['condition'] or
                self.movingcue_assay['division_due'] != self.post_spec['division_due']):
            raise ValueError('Moving-cue protocol/state mismatch')
        expected = [event for event in self.regulatory.events
                    if event['time'] > self.movingcue_assay['origin']+1e-12]
        if len(expected) != len(self.cue_events):
            raise ValueError('Missing or duplicated moving-cue birth evidence')
        for native, event in zip(expected, self.cue_events):
            for key in ('time', 'parent', 'ids_before', 'ids_after'):
                if native[key] != event[key]:
                    raise ValueError('Moving-cue/native birth evidence mismatch')
            if [cell for cell in native['ids_after'] if cell not in native['ids_before']] != event['children']:
                raise ValueError('Moving-cue/native daughters mismatch')
            before, after = event['before'], event['after']
            for key in ('schema', 'case', 'spec', 'reservoir_capacity'):
                if before[key] != after[key]:
                    raise ValueError('Division changed the finite reservoir specification')
            for parts in ('1', '2'):
                for key in ('reservoir', 'reservoir_correction', 'initial_reservoir',
                            'transfer', 'transfer_correction', 'reservoir_concentration'):
                    if before['paths'][parts][key] != after['paths'][parts][key]:
                        raise ValueError('Division changed the finite reservoir stock/ledger')

    @torch.inference_mode()
    def step(self):
        # Original validation uses original adhesion, projection and force as a
        # single branch while retaining the same cue state and event recorder.
        if self.original_spatial:
            return MemoryProliferationGpu.step(self)
        return Candidate.step(self)

    def _complete_division(self, *args, **kwargs):
        self._advance_regulation()
        before = self.regulatory.summary()
        ids_before = self.ids.tolist()
        stocks = {key: {p: value.clone() for p, value in getattr(self.regulatory, key).items()}
                  for key in CUE_ARRAYS}
        super()._complete_division(*args, **kwargs)
        for key, paths in stocks.items():
            if any(not torch.equal(getattr(self.regulatory, key)[p], value) for p, value in paths.items()):
                raise FloatingPointError('Division changed or duplicated a finite reservoir/transfer ledger')
        event = self.event_audits[-1]
        self.cue_events.append(dict(time=self.time, parent=event['parent'], children=event['children'],
            ids_before=ids_before, ids_after=self.ids.tolist(), before=before, after=self.regulatory.summary()))

    def checkpoint(self, path):
        self._validate_cue_adapter()
        namespace = dict(original.MemoryProliferationGpu.checkpoint.__globals__,
                         BACKEND=BACKEND, provenance=provenance, pack_regulation=pack_cue_regulation)

        def writer(destination, payload, **kwargs):
            original.write_npz(destination, dict(payload, speed_variant=np.array(self.speed_variant),
                movingcue_assay=np.array(json.dumps(self.movingcue_assay, allow_nan=False)),
                cue_events=np.array(json.dumps(self.cue_events, allow_nan=False))), **kwargs)

        namespace['write_npz'] = writer
        FunctionType(original.MemoryProliferationGpu.checkpoint.__code__, namespace)(self, path)

    @classmethod
    def restore(cls, path, device='cuda:0'):
        # Validate assay evidence before large spatial allocations. The parent
        # function independently checks its entire native/mechanical checkpoint.
        with np.load(path, allow_pickle=False) as data:
            if str(data.get('numerical_backend', '')) != BACKEND:
                raise ValueError('Explicit moving-cue checkpoint required')
            if not {'movingcue_assay', 'cue_events', 'speed_variant'} <= set(data):
                raise ValueError('Incomplete moving-cue checkpoint evidence')
            assay = _assay_metadata(json.loads(str(data['movingcue_assay'])))
            events = json.loads(str(data['cue_events']))
            variant = str(data['speed_variant'])
            if variant != 'combined' or not isinstance(events, list):
                raise ValueError('Invalid moving-cue backend/events')
        function = original.MemoryProliferationGpu.restore.__func__
        namespace = dict(function.__globals__, BACKEND=BACKEND, provenance=provenance,
                         unpack_regulation=unpack_cue_regulation)
        sim = FunctionType(function.__code__, namespace)(cls, path, device)
        for key in CUE_ARRAYS:
            setattr(sim.regulatory, key, {p: x.to(sim.device) for p, x in getattr(sim.regulatory, key).items()})
        sim.speed_variant, sim.movingcue_assay, sim.cue_events = variant, assay, events
        sim._validate_cue_adapter()
        sim.regulatory.audit()
        return sim


def fingerprint(sim):
    """Extend the full original fingerprint with every explicit assay field."""
    sim.regulatory.audit()
    result = parent_fingerprint(sim)
    payload = pack_cue_regulation(sim.regulatory)
    arrays = {}
    for key, value in payload.items():
        if key.startswith('cue_') and key != 'cue_metadata':
            arrays[key] = dict(shape=list(value.shape), dtype=str(value.dtype),
                              sha256=hashlib.sha256(value.tobytes()).hexdigest())
    result.update(cue_arrays=arrays, cue_state=json.loads(str(payload['cue_metadata'])),
                  cue_events=sim.cue_events, movingcue_assay=sim.movingcue_assay,
                  speed_variant=sim.speed_variant, numerical_backend=BACKEND)
    return json.loads(json.dumps(result, allow_nan=False))
