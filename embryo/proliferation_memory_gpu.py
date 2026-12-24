"""Memory-bounded whole-generation adapter with unchanged arithmetic.

The v1 adapter and its provenance stay immutable. This version drops completed
force temporaries and releases replaceable workspace before a birth reallocates
it. Emptying the CUDA cache occurs only at workspace allocation, not each step.
Legacy checkpoints require explicit import; new checkpoints name this backend.
"""
from dataclasses import asdict
from functools import lru_cache
import json
from pathlib import Path
import numpy as np
import torch
from .checkpoint_io import write_npz
from .development_gpu import DevelopmentGpu, METHOD, SCHEMA, chemical, call, ring_force, project_phase, torch_scale
from .fresh_regulatory_gpu import FreshRegulatoryGpu
from .proliferation_gpu import ProliferationGpu, spatial_force, provenance as legacy_provenance
from .gpu_precision_control import force as original_force
from .regulatory_checkpoint import pack_regulation, unpack_regulation, pack_native, unpack_native, ARRAYS, PATH_ARRAYS, digest

BACKEND = 'whole-generation-regulatory-memory-v2'
WORKSPACE = ('h', 'shell', 'shell2', 'occupied', 'excluded', 'gamma', 'updated',
             'partial', 'geometry', 'union_partial', 'quality')


@lru_cache(maxsize=1)
def provenance():
    return dict(backend=BACKEND, parent=legacy_provenance(), adapter_sha256=digest(__file__),
                scope='Workspace lifetimes only; unchanged update and birth arithmetic')


class MemoryProliferationGpu(ProliferationGpu):
    numerical_backend = BACKEND

    def _allocate(self):
        # Geometry needed by the birth has already been cloned. These arrays
        # are completely overwritten by _allocate/refresh before their next use.
        for name in WORKSPACE:
            if hasattr(self, name):
                delattr(self, name)
        torch.cuda.empty_cache()
        DevelopmentGpu._allocate(self)

    @classmethod
    def import_legacy(cls, path, device='cuda:0'):
        # Use the v1 validator and its exact provenance, without relabeling files
        # or accepting an incomplete diagnostic endpoint as a restart.
        sim = ProliferationGpu.restore(path, device)
        sim.__class__ = cls
        return sim

    @classmethod
    def from_fresh(cls, *args, **kwargs):
        sim = ProliferationGpu.from_fresh(*args, **kwargs)
        sim.__class__ = cls
        return sim

    @torch.inference_mode()
    def step(self):
        # Same causal splitting as RegulatoryFeedbackGpu.step; only force count
        # validation and successive-generation event dispatch differ.
        if not hasattr(self, 'feedback_spec'):
            raise ValueError('Declare regulatory feedback before stepping')
        self.validate_capabilities(); c = self.config
        _, delta, normalized, _ = self.matrices()
        u, e = chemical.TorchStepper(delta, c.dt, c.signal_beta, c.signal_da, c.signal_dh)(
            torch.stack((self.activator, self.inhibitor)), self.chemical_correction)
        self.activator, self.inhibitor = u; self.chemical_correction = e
        p = torch.empty_like(self.polarity); aligned = (normalized@self.polarity).contiguous()
        call('gpu_polarity', [self.polarity, self.geometry[:, 4:].contiguous(), torch.ones_like(self.activator), aligned, p],
             (len(self.ids), c.dt, c.polarity_rate, c.polarity_alignment, c.polarity_decay))
        self.polarity = p
        tensions, adhesion, contrast, _ = self.coefficients()
        attraction = (adhesion@self.shell2.flatten(1)).reshape(self.phi.shape)
        old = self.geometry[:, 0].clone(); vf = c.volume_stiffness*(self.target-old)/self.target
        before = (u*old).sum(1)
        tensors = [self.phi, self.excluded, attraction, self.geometry[:, 1:4].contiguous(), self.polarity,
                   tensions, vf, self.gamma, self.updated, self.quality, self.phase_carry, self.rounding]
        if self.host.divisions:
            events = np.zeros((len(self.ids), 7))
            for i, cell in enumerate(self.ids):
                event = self.host.divisions.get(int(cell))
                if event is not None:
                    progress = np.clip((self.time-event['start'])/c.cytokinesis_duration, 0, 1)
                    events[i] = [1, *event['axis'], event['offset'], event['radius'], progress**2*(3-2*progress)]
            ring_force(tensors+[torch.as_tensor(events, device=self.device)],
                       (len(self.ids), c.grid, self.dx, c.extent, c.interface_width, contrast, c.repulsion, c.dt, c.ring_strength))
        else:
            fn = original_force if self.original_spatial else spatial_force
            fn(tensors, (len(self.ids), c.grid, 1, self.dx, c.extent, c.interface_width, contrast, c.repulsion, c.dt))
        self.phi, self.updated = self.updated, self.phi
        self.clipped_fraction = float(self.quality[0])/self.phi.numel(); self.volume_projection_max = 0.
        if bool(self.quality[1]) or self.clipped_fraction:
            raise FloatingPointError('Invalid/clipped fresh regulatory update')
        for i, cell in enumerate(self.ids):
            event = self.host.divisions.get(int(cell))
            if event is not None:
                field, carry, shift = project_phase(self.phi[i], self.phase_carry[i], event['volume'], self.dx)
                self.phi[i].copy_(field); self.phase_carry[i].copy_(carry)
                self.volume_projection_max = max(self.volume_projection_max, shift)
        self.refresh()
        u, e = torch_scale(u, self.chemical_correction, old/self.geometry[:, 0])
        self.activator, self.inhibitor = u; self.chemical_correction = e
        self._dilution_error = (((u*self.geometry[:, 0]).sum(1)/before)-1).abs().max()
        # Completed force temporaries must not keep old full fields alive at birth.
        del tensors, attraction
        self.step_number += 1; self.time = self.step_number*c.dt; self._finish_divisions()
        self.host.time, self.host.step_number = self.time, self.step_number
        while len(self.ids)+len(self.host.divisions) < c.max_cells and np.any(self.host.due <= self.time):
            self.divide(int(np.argmin(self.host.due)))
        self._advance_regulation()


    def checkpoint(self, path):
        self.validate_capabilities(); h, r = self.host, self.regulatory
        if self.original_spatial or r.time != self.time or r.ids != self.ids.tolist():
            raise ValueError('Checkpoint requires a completed optimized coupled step')
        metadata = dict(config=asdict(self.config), time=self.time, step_number=self.step_number, next_id=h.next_id,
            initial_volume=h.initial_volume, lineage=h.lineage, rng=h.rng.bit_generator.state,
            fate_rng=h.fate_rng.bit_generator.state, signal_rng=h.signal_rng.bit_generator.state, schema_version=3,
            divisions=h.divisions, graph_events=h.graph_events, volume_projection_max=self.volume_projection_max,
            clipped_fraction=self.clipped_fraction)
        out = {k: getattr(self, k).cpu().numpy() for k in ('phi', 'target', 'activator', 'inhibitor', 'polarity',
                'phase_carry', 'rounding', 'chemical_correction', 'quality')}
        out.update(ids=self.ids, parents=h.parents, due=h.due, fate=h.fate,
            metadata=np.array(json.dumps(metadata)), attribute_mode=np.array(h.attribute_mode), attribute_schema=np.array(1),
            precision_arm=np.array('phase_carry'), chemical_method=np.array(METHOD), development_schema=np.array(SCHEMA),
            event_audits=np.array(json.dumps(self.event_audits)), numerical_backend=np.array(BACKEND),
            backend_provenance=np.array(json.dumps(provenance())), fresh_spec=np.array(json.dumps(self.fresh_spec)),
            addresses=np.array(json.dumps(self.addresses)), feedback_spec=np.array(json.dumps(self.feedback_spec)),
            recorded_divisions=np.array(json.dumps(self.recorded_divisions)), native_epoch_count=np.array(len(self.native_epochs)),
            diagnostic_state=np.array(json.dumps(dict(dilution_amount_error=self.dilution_amount_error,
                dilution_error=float(getattr(self, '_dilution_error', 0.)), volume_projection_max=self.volume_projection_max,
                clipped_fraction=self.clipped_fraction))))
        out.update(pack_regulation(r)); out.update(pack_native(self.native_epochs))
        out['proliferation_spec']=np.array(json.dumps(self.post_spec))
        write_npz(path, out, compression=1)


    @classmethod
    def restore(cls, path, device='cuda:0'):
        with np.load(path, allow_pickle=False) as z:
            if str(z.get('numerical_backend', '')) != BACKEND:
                raise ValueError('Explicit fresh regulatory checkpoint required')
            if json.loads(str(z['backend_provenance'])) != provenance():
                raise ValueError('Fresh regulatory provenance mismatch')
            r = unpack_regulation(z, 'cpu'); native = unpack_native(z, int(z['native_epoch_count']), r)
            m = json.loads(str(z['metadata']))
            if r.time != m['time'] or r.ids != z['ids'].tolist():
                raise ValueError('Regulatory/mechanical checkpoint mismatch')
            feedback = json.loads(str(z['feedback_spec'])); spec = json.loads(str(z['fresh_spec']))
            post_spec=json.loads(str(z['proliferation_spec']))
            addresses = {int(k): v for k, v in json.loads(str(z['addresses'])).items()}
            recorded = json.loads(str(z['recorded_divisions'])); quality = z['quality'].copy()
            diagnostic = json.loads(str(z['diagnostic_state']))
            if quality.dtype != np.int32 or quality.shape != (2,) or np.any(quality < 0):
                raise ValueError('Invalid retained quality counters')
        sim = DevelopmentGpu.restore.__func__(cls, path, device)
        sim.addresses, sim.fresh_spec = addresses, spec
        sim.post_spec=post_spec
        for k in ARRAYS:
            setattr(r, k, getattr(r, k).to(sim.device))
        for k in PATH_ARRAYS:
            setattr(r, k, {parts: x.to(sim.device) for parts, x in getattr(r, k).items()})
        sim.regulatory, sim.native_epochs, sim.recorded_divisions = r, native, recorded
        sim.attach_feedback(feedback)
        v, g = sim.regulatory_geometry()
        if not torch.equal(v, r.v) or not torch.equal(g, r.g):
            raise ValueError('Fresh checkpoint geometry reconstruction differs')
        sim.quality.copy_(torch.as_tensor(quality, device=sim.device))
        for k in ('dilution_amount_error', 'volume_projection_max', 'clipped_fraction'):
            setattr(sim, k, diagnostic[k])
        sim._dilution_error = torch.tensor(diagnostic['dilution_error'], dtype=torch.float64, device=sim.device)
        sim.validate_capabilities()
        return sim

