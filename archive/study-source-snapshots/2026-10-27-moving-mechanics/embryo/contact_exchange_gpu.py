"""Explicit contact-law adapter for qualified, constant-adhesion mature runs.

Only chemical transport changes. The original optimized step and its separate
polarity alignment graph are inherited verbatim. Checkpoints have a distinct
backend tag so an old reader cannot silently resume with the wrong transport.
"""
import json
from pathlib import Path

import numpy as np
import torch

from .checkpoint_io import SinglePassOptimizedGpu, payload, write_npz
from .development_gpu import DevelopmentGpu, METHOD
from .development_reference import ReferenceDevelopment
from .optimized_mature_gpu import provenance, file_hash
from .transport import conservative_transport, transport_graph

BACKEND = 'optimized-mature-contact-transport-v1'


def validate_spec(spec):
    if (not isinstance(spec, dict) or set(spec) != {'law', 'reference_length'} or
            spec['law'] not in ('distance', 'membrane') or
            isinstance(spec['reference_length'], bool) or
            not np.isfinite(spec['reference_length']) or spec['reference_length'] <= 0):
        raise ValueError('An explicit law and fixed positive reference length are required')


def adapter_provenance():
    return {name: file_hash(Path(__file__).with_name(name))
            for name in ('contact_exchange_gpu.py', 'checkpoint_io.py')}


def membrane_matrices(conductance, volumes, centers, reference_length):
    """Tiny float64 Torch matrix update; no host transfer or degree normalization.

    Input is the existing retained area/distance conductance. Its support and
    symmetry are already checked by the underlying geometry implementation.
    The calibration is a fixed external parameter, never fitted to this graph.
    """
    distance = torch.linalg.vector_norm(centers[:, None] - centers[None, :], dim=-1)
    g = conductance * distance / reference_length
    delta = (g - torch.diag(g.sum(1))) / volumes[:, None]
    return delta, g


class ContactTransportGpu(SinglePassOptimizedGpu):
    numerical_backend = BACKEND
    transport_spec = None

    def matrices(self):
        contact, delta, normalized, g = super().matrices()
        spec = self.transport_spec
        if spec is None:
            raise ValueError('Explicit transport preparation required')
        if spec['law'] == 'membrane':
            delta, g = membrane_matrices(g, self.geometry[:, 0], self.geometry[:, 1:4],
                                         spec['reference_length'])
        # In particular, never rebuild `normalized` from membrane conductances.
        return contact, delta, normalized, g

    @classmethod
    def from_development(cls, path, spec, device='cuda:0'):
        validate_spec(spec)
        with np.load(path, allow_pickle=False) as z:
            if 'numerical_backend' in z or 'withdrawal' in z:
                raise ValueError('Expected an unmodified developmental source')
        # This explicit conversion preserves phase carry and chemical correction.
        sim = DevelopmentGpu.restore.__func__(cls, path, device)
        sim.transport_spec = dict(spec)
        sim.withdrawal = dict(cell_id=int(sim.ids[0]), origin=sim.time,
                              duration=0., final_scale=1.)
        sim.backend_origin = dict(source_sha256=file_hash(path), source_backend=METHOD)
        return sim

    def checkpoint(self, path):
        validate_spec(self.transport_spec)
        self._check_intact()
        data = payload(self)
        data.update(numerical_backend=np.array(BACKEND),
                    transport_spec=np.array(json.dumps(self.transport_spec)),
                    transport_adapter_provenance=np.array(json.dumps(adapter_provenance())))
        write_npz(path, data, compression=self.checkpoint_compression)

    def _check_intact(self):
        w = self.withdrawal
        if (w is None or w['final_scale'] != 1. or w['duration'] != 0. or
                w['cell_id'] not in self.ids or w['origin'] > self.time):
            raise ValueError('Contact-law assay requires intact chemical contacts')

    @classmethod
    def restore(cls, path, device='cuda:0'):
        with np.load(path, allow_pickle=False) as z:
            if str(z.get('numerical_backend', '')) != BACKEND:
                raise ValueError('Use explicit from_development conversion')
            spec = json.loads(str(z['transport_spec']))
            validate_spec(spec)
            if json.loads(str(z['backend_provenance'])) != provenance():
                raise ValueError('Optimized kernel provenance mismatch')
            if json.loads(str(z['transport_adapter_provenance'])) != adapter_provenance():
                raise ValueError('Transport adapter provenance mismatch')
            origin = json.loads(str(z['backend_origin']))
            withdrawal = json.loads(str(z['withdrawal']))
        sim = DevelopmentGpu.restore.__func__(cls, path, device)
        sim.transport_spec, sim.backend_origin, sim.withdrawal = spec, origin, withdrawal
        sim._check_intact()
        return sim


class ContactTransportReference(ReferenceDevelopment):
    """Independent CPU area construction; mechanics/polarity use existing code."""
    transport_spec = None

    def signaling_graph(self, contacts=None):
        spec = self.transport_spec
        validate_spec(spec)
        if spec['law'] == 'distance':
            return super().signaling_graph(contacts)
        if contacts is None:
            contacts = self.contacts()[0]
        w = .5 * (contacts + contacts.T)
        np.fill_diagonal(w, 0.)
        w[w < self.config.graph_contact_cutoff * w.max()] = 0.
        area = 6 * np.sqrt(2.) * w / self.config.interface_width
        g = area / spec['reference_length']
        return transport_graph(conservative_transport(g, self.volumes()))
