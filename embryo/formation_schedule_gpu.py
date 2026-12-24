"""Declared two-family cleavage schedules during regulatory-profile formation.

Inherits the accepted 32-to-34 timestep, force, ring, birth and daughter-cycle
logic. Only the explicitly registered starting time and maternal due times differ.
"""
from dataclasses import asdict, replace
from functools import lru_cache
import json
from pathlib import Path
import numpy as np
import torch
from .checkpoint_io import write_npz
from .development_gpu import DevelopmentGpu, METHOD, SCHEMA
from .fresh_regulatory_gpu import FreshRegulatoryGpu
from .post_pattern_gpu import PostPatternGpu, provenance as parent_provenance
from .regulatory_checkpoint import pack_regulation, unpack_regulation, pack_native, unpack_native, ARRAYS, PATH_ARRAYS, digest

BACKEND='scheduled-two-family-regulatory-v1'


@lru_cache(maxsize=1)
def provenance():
    return dict(backend=BACKEND,parent=parent_provenance(),adapter_sha256=digest(__file__),
        scope='Two nonsister mothers; explicit entry and staggered due times; inherited equations')


def validate_schedule(selected,origin,due):
    """Validate declared timing without selecting cells or reading outcomes."""
    if len(selected)!=2 or len(set(selected))!=2 or any(not isinstance(a,str) or not a for a in selected):
        raise ValueError('Exactly two distinct maternal addresses required')
    if selected[0][:-1]==selected[1][:-1]:
        raise ValueError('Select nonsister mothers')
    times=np.asarray(due,dtype=float)
    if not np.isfinite(origin) or times.shape!=(2,) or not np.isfinite(times).all() or not origin<times[0]<times[1]:
        raise ValueError('Declare two finite increasing due times after entry')


class ScheduledFormationGpu(PostPatternGpu):
    numerical_backend=BACKEND

    @classmethod
    def from_fresh(cls,path,condition,selected,device='cuda:0',*,origin,due):
        validate_schedule(selected,origin,due)
        if condition not in ('no_division','division') or len(selected)!=2 or len(set(selected))!=2:
            raise ValueError('Declare a condition and two distinct maternal addresses')
        if selected[0][:-1]==selected[1][:-1]:raise ValueError('Select nonsister mothers')
        sim=FreshRegulatoryGpu.restore(path,device)
        if abs(sim.time-origin)>1e-12 or len(sim.ids)!=32 or sim.host.divisions:
            raise ValueError('Intact declared-entry, 32-cell, nondividing source required')
        if not set(selected)<=set(sim.addresses.values()):raise ValueError('Unknown mother')
        sim.__class__=cls;sim.config=replace(sim.config,max_cells=34);sim.host.config=sim.config
        sim.post_spec=dict(condition=condition,selected=list(selected),origin=float(origin),
            starting_addresses=sorted(sim.addresses.values()),source=str(Path(path).resolve()),
            source_sha256=digest(path),division_due=dict(zip(selected,map(float,due))))
        sim.host.due[:]=np.inf
        if condition=='division':
            for i,cell in enumerate(sim.ids):
                address=sim.addresses[int(cell)]
                if address in selected:sim.host.due[i]=sim.post_spec['division_due'][address]
        sim.validate_capabilities();return sim

    def validate_capabilities(self):
        super().validate_capabilities()
        s=self.post_spec
        if list(s['division_due'])!=s['selected']:
            raise ValueError('Schedule keys must match the selected mother order')
        validate_schedule(s['selected'],s['origin'],list(s['division_due'].values()))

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
        out['formation_schedule_spec']=np.array(json.dumps(self.post_spec))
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
            post_spec=json.loads(str(z['formation_schedule_spec']))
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

