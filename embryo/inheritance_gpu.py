"""Opt-in one-generation pilot: existing cleavage with optimized spatial kernels.

This adapter does not widen the accepted mature backends. It supports only
feedback-off 16-to-32 development, and disables daughter divisions explicitly.
No constant-adhesion reduction is used: attraction remains a full torch product.
"""
from dataclasses import asdict
from functools import lru_cache
import json

import numpy as np
import torch

from .development_gpu import (DevelopmentGpu, METHOD, SCHEMA, chemical, call,
                              ring_force, project_phase, torch_scale)
from .optimized_mature_gpu import library, fast_geometry, provenance as spatial_provenance, file_hash
from .checkpoint_io import write_npz
from .compensated_moving import validate_correction

BACKEND = 'optimized-one-generation-inheritance-v1'


@lru_cache(maxsize=1)
def provenance():
    return dict(backend=BACKEND, adapter_sha256=file_hash(__file__),
                spatial=spatial_provenance(),
                cleavage='unchanged DevelopmentGpu ring/projection/partition',
                attraction='float64 PyTorch full matrix product')


def validate_host(host):
    c = host.config
    if (not 16 <= len(host.ids) <= 32 or c.max_cells not in (16, 32)
            or len(host.ids)+len(host.divisions) > c.max_cells):
        raise ValueError('Pilot requires 16-to-32 cells with valid division capacity')
    if c.feedback or c.differentiation or np.any(host.fate):
        raise ValueError('Pilot requires feedback-off unfated cells')


def spatial_force(tensors, scalars):
    """Use the existing count-generic CUDA kernel, with a separate bounded API."""
    if len(tensors) != 12 or len(scalars) != 9:
        raise ValueError('Wrong force argument count')
    count, n, carry = scalars[:3]
    field = (count, n, n, n)
    shapes = (field, field, field, (count, 3), (count, 3), (count,), (count,),
              field, field, (2,), field, (2,))
    kinds = (torch.float32, torch.float32, torch.float64, torch.float64, torch.float64,
             torch.float64, torch.float64, torch.float64, torch.float32,
             torch.int32, torch.float64, torch.int32)
    device = tensors[0].device
    if not 16 <= count <= 32 or carry != 1:
        raise ValueError('Unsupported pilot cell count or missing phase carry')
    if any(not x.is_cuda or x.device != device or not x.is_contiguous()
           or x.dtype != dtype or tuple(x.shape) != shape
           for x, dtype, shape in zip(tensors, kinds, shapes)):
        raise ValueError('Invalid inheritance force buffers')
    code = library().fast_force(*[x.data_ptr() for x in tensors], *scalars,
        torch.cuda.current_stream(device).cuda_stream, device.index)
    if code:
        raise RuntimeError('Inheritance spatial force failed: '+str(code))


class InheritanceGpu(DevelopmentGpu):
    numerical_backend = BACKEND

    def __init__(self, host, device='cuda:0', *, _restore=False):
        if not _restore:
            raise ValueError('Use an explicit developmental conversion or named restore')
        validate_host(host)
        super().__init__(host, device, _restore=True)

    def validate_capabilities(self):
        validate_host(self.host)

    def refresh(self):
        call('gpu_arrays', [self.phi, self.h, self.shell, self.shell2,
                            self.occupied, self.excluded], (len(self.ids), self.config.grid))
        fast_geometry(self)

    @classmethod
    def from_development(cls, path, device='cuda:0'):
        with np.load(path, allow_pickle=False) as z:
            if 'numerical_backend' in z:
                raise ValueError('Expected an original developmental checkpoint')
        sim = DevelopmentGpu.restore.__func__(cls, path, device)
        sim.backend_origin = dict(source_sha256=file_hash(path), source_backend=METHOD)
        sim.pilot = None
        return sim

    def _complete_division(self, *args, **kwargs):
        # Retain the original partition and its RNG consumption. Only future
        # daughter timers are disabled: the experiment permits one generation.
        super()._complete_division(*args, **kwargs)
        self.host.due[-2:] = np.inf

    @torch.inference_mode()
    def step(self):
        self.validate_capabilities()
        c = self.config
        _, delta, normalized, _ = self.matrices()
        u, e = chemical.TorchStepper(delta, c.dt, c.signal_beta, c.signal_da, c.signal_dh)(
            torch.stack((self.activator, self.inhibitor)), self.chemical_correction)
        self.activator, self.inhibitor = u
        self.chemical_correction = e
        if c.polarity_enabled:
            p = torch.empty_like(self.polarity)
            aligned = (normalized@self.polarity).contiguous()
            call('gpu_polarity', [self.polarity, self.geometry[:, 4:].contiguous(),
                                 self.activator, aligned, p],
                 (len(self.ids), c.dt, c.polarity_rate, c.polarity_alignment, c.polarity_decay))
            self.polarity = p
        tensions = torch.full_like(self.activator, c.surface_tension)
        adhesion = torch.full_like(delta, c.adhesion)
        adhesion.fill_diagonal_(0)
        attraction = (adhesion@self.shell2.flatten(1)).reshape(self.phi.shape)
        old = self.geometry[:, 0].clone()
        vf = c.volume_stiffness*(self.target-old)/self.target
        before = (u*old).sum(1)
        tensors = [self.phi, self.excluded, attraction, self.geometry[:, 1:4].contiguous(),
                   self.polarity, tensions, vf, self.gamma, self.updated, self.quality,
                   self.phase_carry, self.rounding]
        if self.host.divisions:
            events = np.zeros((len(self.ids), 7))
            for i, cell in enumerate(self.ids):
                event = self.host.divisions.get(int(cell))
                if event is not None:
                    progress = np.clip((self.time-event['start'])/c.cytokinesis_duration, 0, 1)
                    events[i] = [1, *event['axis'], event['offset'], event['radius'],
                                 progress**2*(3-2*progress)]
            ring_force(tensors+[torch.as_tensor(events, device=self.device)],
                       (len(self.ids), c.grid, self.dx, c.extent, c.interface_width,
                        0., c.repulsion, c.dt, c.ring_strength))
        else:
            spatial_force(tensors, (len(self.ids), c.grid, 1, self.dx, c.extent,
                                   c.interface_width, 0., c.repulsion, c.dt))
        self.phi, self.updated = self.updated, self.phi
        self.clipped_fraction = float(self.quality[0])/self.phi.numel()
        self.volume_projection_max = 0.
        if bool(self.quality[1]) or self.clipped_fraction:
            raise FloatingPointError('Invalid/clipped inheritance mechanics update')
        for i, cell in enumerate(self.ids):
            event = self.host.divisions.get(int(cell))
            if event is not None:
                field, carry, shift = project_phase(self.phi[i], self.phase_carry[i], event['volume'], self.dx)
                self.phi[i].copy_(field)
                self.phase_carry[i].copy_(carry)
                self.volume_projection_max = max(self.volume_projection_max, shift)
        self.refresh()
        u, e = torch_scale(u, self.chemical_correction, old/self.geometry[:, 0])
        self.activator, self.inhibitor = u
        self.chemical_correction = e
        self._dilution_error = (((u*self.geometry[:, 0]).sum(1)/before)-1).abs().max()
        self.step_number += 1
        self.time = self.step_number*c.dt
        self._finish_divisions()
        self.host.time, self.host.step_number = self.time, self.step_number
        while len(self.ids)+len(self.host.divisions) < c.max_cells and np.any(self.host.due <= self.time):
            self.divide(int(np.argmin(self.host.due)))

    def checkpoint(self, path):
        self.validate_capabilities()
        h = self.to_cpu()
        meta = dict(config=asdict(h.config), time=h.time, step_number=h.step_number,
                    next_id=h.next_id, initial_volume=h.initial_volume, lineage=h.lineage,
                    rng=h.rng.bit_generator.state, fate_rng=h.fate_rng.bit_generator.state,
                    signal_rng=h.signal_rng.bit_generator.state, schema_version=3,
                    divisions=h.divisions, graph_events=h.graph_events,
                    volume_projection_max=h.volume_projection_max, clipped_fraction=h.clipped_fraction)
        out = {key: getattr(h, key) for key in
               ('phi', 'target', 'fate', 'activator', 'inhibitor', 'polarity', 'ids', 'parents', 'due')}
        correction = self.chemical_correction.cpu().numpy()
        validate_correction(np.stack((out['activator'], out['inhibitor'])), correction)
        out.update(metadata=np.array(json.dumps(meta)), attribute_mode=np.array(h.attribute_mode),
                   attribute_schema=np.array(1), phase_carry=self.phase_carry.cpu().numpy(),
                   rounding=self.rounding.cpu().numpy(), precision_arm=np.array('phase_carry'),
                   chemical_correction=correction, chemical_method=np.array(METHOD), development_schema=np.array(SCHEMA),
                   event_audits=np.array(json.dumps(self.event_audits)), numerical_backend=np.array(BACKEND),
                   backend_provenance=np.array(json.dumps(provenance())),
                   backend_origin=np.array(json.dumps(self.backend_origin)), inheritance_pilot=np.array(json.dumps(self.pilot)))
        write_npz(path, out, compression=1)

    @classmethod
    def restore(cls, path, device='cuda:0'):
        with np.load(path, allow_pickle=False) as z:
            if str(z.get('numerical_backend', '')) != BACKEND:
                raise ValueError('Explicit inheritance backend required')
            if json.loads(str(z['backend_provenance'])) != provenance():
                raise ValueError('Inheritance backend provenance mismatch')
            origin = json.loads(str(z['backend_origin']))
            pilot = json.loads(str(z['inheritance_pilot']))
        sim = DevelopmentGpu.restore.__func__(cls, path, device)
        sim.backend_origin, sim.pilot = origin, pilot
        return sim
