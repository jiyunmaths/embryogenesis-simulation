"""Opt-in mature mechanics: optimized spatial kernels, general matrix adhesion.

No constant-adhesion shortcut, division, transport intervention or chemistry
reset. Actual-state prefixes and finite-window checks are required per study.
"""
from dataclasses import asdict
from functools import lru_cache
import json
import numpy as np
import torch

from .development_gpu import DevelopmentGpu, METHOD, SCHEMA, chemical, call, torch_scale
from .optimized_mature_gpu import fast_geometry, fast_force, provenance as spatial_provenance, file_hash
from .checkpoint_io import write_npz
from .compensated_moving import validate_correction

BACKEND = 'optimized-mature-general-adhesion-v1'


@lru_cache(maxsize=1)
def provenance():
    return dict(backend=BACKEND, adapter_sha256=file_hash(__file__),
                spatial=spatial_provenance(), attraction='float64 PyTorch full matrix product')


def validate_host(host):
    if len(host.ids) != 16 or host.config.max_cells != 16 or host.divisions:
        raise ValueError('General mature backend requires 16 cells and no active/future division')
    if host.config.differentiation or np.any(host.fate):
        raise ValueError('Prescribed fate is unsupported')


def material_coefficients(activator, config):
    r = torch.tanh(activator-1)
    tension = torch.full_like(activator, config.surface_tension)
    adhesion = torch.full((len(r), len(r)), config.adhesion, dtype=r.dtype, device=r.device)
    if config.feedback:
        tension *= 1+config.fate_tension*r
        adhesion *= 1+config.fate_adhesion*r[:, None]*r[None, :]
    adhesion.fill_diagonal_(0)
    return tension, adhesion


class MatureMechanicsGpu(DevelopmentGpu):
    numerical_backend = BACKEND

    def __init__(self, host, device='cuda:0', *, _restore=False):
        if not _restore:
            raise ValueError('Use explicit from_development conversion or named restore')
        validate_host(host)
        super().__init__(host, device, _restore=True)

    def validate_capabilities(self):
        validate_host(self.host)
        if len(self.ids) != 16:
            raise ValueError('Mature cell count changed')

    def divide(self, *args, **kwargs):
        raise ValueError('This backend does not support division')

    def refresh(self):
        call('gpu_arrays', [self.phi, self.h, self.shell, self.shell2, self.occupied, self.excluded],
             (len(self.ids), self.config.grid))
        fast_geometry(self)

    @classmethod
    def from_development(cls, path, device='cuda:0'):
        with np.load(path, allow_pickle=False) as z:
            if 'numerical_backend' in z:
                raise ValueError('Explicit transition requires an original development checkpoint')
        sim = DevelopmentGpu.restore.__func__(cls, path, device)
        sim.backend_origin = dict(source_sha256=file_hash(path), source_backend=METHOD)
        return sim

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
            call('gpu_polarity', [self.polarity, self.geometry[:, 4:].contiguous(), self.activator, aligned, p],
                 (len(self.ids), c.dt, c.polarity_rate, c.polarity_alignment, c.polarity_decay))
            self.polarity = p
        tensions, adhesion = material_coefficients(self.activator, c)
        attraction = (adhesion@self.shell2.flatten(1)).reshape(self.phi.shape)
        old = self.geometry[:, 0].clone()
        vf = c.volume_stiffness*(self.target-old)/self.target
        before = (u*old).sum(1)
        contrast = c.polarity_tension if c.feedback and c.polarity_enabled else 0.
        fast_force([self.phi, self.excluded, attraction, self.geometry[:, 1:4].contiguous(),
                    self.polarity, tensions, vf, self.gamma, self.updated, self.quality,
                    self.phase_carry, self.rounding],
                   (len(self.ids), c.grid, 1, self.dx, c.extent, c.interface_width, contrast, c.repulsion, c.dt))
        self.phi, self.updated = self.updated, self.phi
        self.clipped_fraction = float(self.quality[0])/self.phi.numel()
        self.volume_projection_max = 0.
        if bool(self.quality[1]) or self.clipped_fraction:
            raise FloatingPointError('Invalid/clipped mature mechanics update')
        self.refresh()
        u, e = torch_scale(u, self.chemical_correction, old/self.geometry[:, 0])
        self.activator, self.inhibitor = u
        self.chemical_correction = e
        self._dilution_error = (((u*self.geometry[:, 0]).sum(1)/before)-1).abs().max()
        self.step_number += 1
        self.time = self.step_number*c.dt
        self.host.time, self.host.step_number = self.time, self.step_number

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
            backend_provenance=np.array(json.dumps(provenance())), backend_origin=np.array(json.dumps(self.backend_origin)))
        write_npz(path, out, compression=1)

    @classmethod
    def restore(cls, path, device='cuda:0'):
        with np.load(path, allow_pickle=False) as z:
            if str(z.get('numerical_backend', '')) != BACKEND:
                raise ValueError('Use explicit from_development conversion')
            if json.loads(str(z['backend_provenance'])) != provenance():
                raise ValueError('General-adhesion backend provenance mismatch')
            origin = json.loads(str(z['backend_origin']))
        sim = DevelopmentGpu.restore.__func__(cls, path, device)
        sim.backend_origin = origin
        return sim
