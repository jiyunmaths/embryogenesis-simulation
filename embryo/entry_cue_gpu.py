"""Synchronous, deterministic cleavage with batched one-time regulatory inputs."""
from dataclasses import asdict
import json

import numpy as np
import torch

from .checkpoint_io import write_npz
from .compensated_chemistry import torch_add
from .development_gpu import DevelopmentGpu, METHOD, SCHEMA
from .fresh_regulatory_gpu import FreshRegulatoryGpu, provenance
from .regulatory_checkpoint import ARRAYS, PATH_ARRAYS, pack_native, pack_regulation, unpack_native, unpack_regulation
from .regulatory_impulse import redistribute_first_daughters

BACKEND = 'synchronous-entry-cue-gpu-v1'
DOSES = (1e-6, .0001, .001, .01, .03, .1, .3)
ARMS = ((0., 1),) + tuple((dose, side) for dose in DOSES for side in (1, -1))


def cleavage_frame(orientation):
    if orientation == 'aligned':
        return np.eye(3)
    if orientation == 'oblique':
        x = np.array([1., 2., 3.]) / np.sqrt(14.)
        y = np.array([-2., 1., 0.]) / np.sqrt(5.)
        return np.stack((x, y, np.cross(x, y)))
    raise ValueError('Unknown entry frame')


def division_normal(generation, frame, covariance, degeneracy):
    if generation == 0:
        return frame[0].copy()
    values, vectors = np.linalg.eigh(covariance)
    basis = vectors[:, values >= values[-1] * (1-degeneracy)]
    # Project generation-ordered axes into the longest-axis eigenspace.
    # A well-resolved projection fixes the sign even for a unique longest axis.
    for i in range(3):
        preferred = frame[(generation+i) % 3]
        projected = basis @ (basis.T @ preferred)
        length = np.linalg.norm(projected)
        if length > .25:
            return projected / length
    raise ValueError('No usable deterministic division normal')


def cue_amounts(amounts, corrections, ids, children):
    if tuple(amounts.shape) != (len(ARMS), 3, 2):
        raise ValueError('The cue requires all preparations at first cleavage')
    before = amounts.clone()
    for i, (eps, side) in enumerate(ARMS[1:], start=1):
        order = children if side == 1 else children[::-1]
        a = amounts[i].cpu().numpy()
        state = np.r_[a.ravel(), np.zeros(3)]
        _, rec = redistribute_first_daughters(state, ids, order, eps)
        increment = torch.empty_like(amounts[i, 0])
        increment[ids.index(order[0])] = rec['delta']
        increment[ids.index(order[1])] = -rec['delta']
        amounts[i, 0], corrections[i, 0] = torch_add(amounts[i, 0], corrections[i, 0], increment)
    err = float(((amounts[:, 0].sum(-1)-before[:, 0].sum(-1)).abs()
                 / before[:, 0].sum(-1).clamp_min(1.)).max())
    if err > 1e-14 or not torch.equal(before[0], amounts[0]) or not torch.equal(before[:, 1:], amounts[:, 1:]):
        raise FloatingPointError('First-cleavage redistribution failed')
    return err


class EntryCueGpu(FreshRegulatoryGpu):
    numerical_backend = BACKEND

    @classmethod
    def start(cls, config, chemistry, orientation, device='cuda:0'):
        if any((config.cycle_jitter, config.signal_partition_noise, config.partition_noise)):
            raise ValueError('Deterministic cleavage requires zero jitter and partition noise')
        sim = super().fresh(config, chemistry, dict(cg=0., ca=0., chi=0.), device)
        sim.frame = cleavage_frame(orientation)
        sim.peak_zero_spread = sim.regulatory.v.new_zeros(3)
        sim.fresh_spec.update(orientation=orientation, random_schedule='generation barrier, deterministic plane',
                              impulse_errors=None, arms=ARMS)
        return sim

    def track_uniformity(self):
        control = self.regulatory.concentrations(2)[0].log()
        spread = control.amax(-1) - control.amin(-1)
        self.peak_zero_spread = torch.maximum(self.peak_zero_spread, spread)
        return spread

    def attach_regulation(self, preparations, config):
        super().attach_regulation(np.repeat(preparations, len(ARMS), axis=0), config)

    def divide(self, index, direction=None):
        if direction is not None:
            raise ValueError('Division planes are fixed by the entry frame and cell shape')
        gen = len(self.addresses[int(self.ids[index])])
        covariance = None
        if gen:
            offsets = (self.xyz-self.geometry[index, 1:4, None, None, None]).flatten(1)
            weights = self.h[index].double().flatten()
            covariance = ((offsets*weights) @ offsets.T / weights.sum()).cpu().numpy()
        normal = division_normal(gen, self.frame, covariance, self.config.axis_degeneracy)
        return DevelopmentGpu.divide(self, index, normal)

    def _ready(self, index, event):
        split = self._cleavage(index, event)
        _, _, neck, overlap, fraction, _ = split
        if neck <= self.config.neck_threshold and overlap <= self.config.division_overlap_tolerance and .1 < fraction < .9:
            return split
        return None

    @torch.inference_mode()
    def _finish_divisions(self):
        pending = self.host.divisions
        if not pending:
            return
        if set(pending) != set(self.ids.tolist()) or len({e['start'] for e in pending.values()}) != 1:
            raise RuntimeError('Asynchronous ring initiation')
        if self.time-next(iter(pending.values()))['start'] < self.config.cytokinesis_duration:
            return
        parents = sorted(pending, key=self.addresses.__getitem__)
        # Do not retain dense daughter arrays for an entire generation at once.
        for parent in parents:
            i = int(np.flatnonzero(self.ids == parent)[0])
            if self._ready(i, pending[parent]) is None:
                return
        self._advance_regulation()
        self.track_uniformity()
        for parent in parents:
            i = int(np.flatnonzero(self.ids == parent)[0])
            split = self._ready(i, pending[parent])
            if split is None:
                raise RuntimeError('Ready mother changed within a zero-time division wave')
            super()._complete_division(i, *split)
        if len(parents) == 1:
            if self.fresh_spec['impulse_errors'] is not None:
                raise RuntimeError('Entry cue already applied')
            r = self.regulatory
            children = self.event_audits[-1]['children']
            self.fresh_spec['impulse_errors'] = [
                cue_amounts(r.amounts[k], r.corrections[k], r.ids, children) for k in (1, 2)]
        if len(set(self.host.due)) != 1:
            raise RuntimeError('Daughter clocks differ within a generation')

    def checkpoint(self, path):
        r, h = self.regulatory, self.host
        if r.time != self.time or r.ids != self.ids.tolist():
            raise ValueError('Checkpoint requires a completed coupled step')
        meta = dict(config=asdict(self.config), time=self.time, step_number=self.step_number,
                    next_id=h.next_id, initial_volume=h.initial_volume, lineage=h.lineage,
                    rng=h.rng.bit_generator.state, fate_rng=h.fate_rng.bit_generator.state,
                    signal_rng=h.signal_rng.bit_generator.state, schema_version=3, divisions=h.divisions,
                    graph_events=h.graph_events, clipped_fraction=self.clipped_fraction,
                    volume_projection_max=self.volume_projection_max)
        data = {k: getattr(self,k).cpu().numpy() for k in
                ('phi','phase_carry','target','activator','inhibitor','polarity','rounding','chemical_correction','quality')}
        data.update(ids=self.ids, parents=h.parents, due=h.due, fate=h.fate, metadata=np.array(json.dumps(meta)),
                    attribute_mode=np.array(h.attribute_mode), attribute_schema=np.array(1),
                    precision_arm=np.array('phase_carry'), chemical_method=np.array(METHOD),
                    development_schema=np.array(SCHEMA), numerical_backend=np.array(BACKEND),
                    event_audits=np.array(json.dumps(self.event_audits)), native_epoch_count=np.array(len(self.native_epochs)),
                    peak_zero_spread=self.peak_zero_spread.cpu().numpy(),
                    entry_meta=np.array(json.dumps(dict(fresh=self.fresh_spec, feedback=self.feedback_spec,
                         addresses=self.addresses, recorded=self.recorded_divisions, parent_backend=provenance()))))
        data.update(pack_native(self.native_epochs))
        data.update(pack_regulation(r))
        write_npz(path, data, compression=1)

    @classmethod
    def restore(cls, path, device='cuda:0'):
        with np.load(path, allow_pickle=False) as z:
            if str(z['numerical_backend']) != BACKEND:
                raise ValueError('Explicit synchronous entry-cue checkpoint required')
            meta = json.loads(str(z['entry_meta']))
            if meta['parent_backend'] != provenance():
                raise ValueError('GPU backend provenance mismatch')
            r = unpack_regulation(z, 'cpu')
            epochs = unpack_native(z, int(z['native_epoch_count']), r)
            quality = z['quality'].copy()
            peak = z['peak_zero_spread'].copy()
        sim = DevelopmentGpu.restore.__func__(cls, path, device)
        sim.fresh_spec = meta['fresh']
        sim.frame = cleavage_frame(sim.fresh_spec['orientation'])
        sim.addresses = {int(i): a for i,a in meta['addresses'].items()}
        sim.recorded_divisions = meta['recorded']
        for name in ARRAYS:
            setattr(r, name, getattr(r,name).to(sim.device))
        for name in PATH_ARRAYS:
            setattr(r, name, {k:v.to(sim.device) for k,v in getattr(r,name).items()})
        sim.regulatory, sim.native_epochs = r, epochs
        sim.peak_zero_spread = torch.as_tensor(peak, device=sim.device)
        sim.attach_feedback(meta['feedback'])
        sim.quality.copy_(torch.as_tensor(quality,device=sim.device))
        v,g = sim.regulatory_geometry()
        if r.ids != sim.ids.tolist() or r.time != sim.time or not torch.equal(v,r.v) or not torch.equal(g,r.g):
            raise ValueError('Restored mechanical and regulatory states differ')
        sim.validate_capabilities()
        return sim
