"""One further asynchronous generation in the whole 32-cell tissue.

Historical adapters retain their original restrictions. This adapter permits
32-to-64 cells with explicit due times and no daughter redivision; force,
transport, ring and conservative birth equations are unchanged.
"""
from dataclasses import asdict, replace
from functools import lru_cache
import json
from pathlib import Path
import numpy as np
import torch
from .checkpoint_io import write_npz
from .development_gpu import DevelopmentGpu, METHOD, SCHEMA, chemical, call, ring_force, project_phase, torch_scale
from .fresh_regulatory_gpu import FreshRegulatoryGpu, provenance as fresh_provenance
from .geometry_recording import compact_geometry
from .gpu_precision_control import force as original_force
from .optimized_mature_gpu import library
from .regulatory_checkpoint import pack_regulation, unpack_regulation, pack_native, unpack_native, ARRAYS, PATH_ARRAYS, digest

BACKEND = 'whole-generation-regulatory-v1'

@lru_cache(maxsize=1)
def provenance():
    return dict(backend=BACKEND, fresh=fresh_provenance(), adapter_sha256=digest(__file__),
                scope='32-to-64 one additional asynchronous generation; unchanged physical equations')

def validate_host(host):
    c=host.config
    if c.max_cells!=64 or not 32<=len(host.ids)<=64 or len(host.ids)+len(host.divisions)>64:
        raise ValueError('Whole-generation continuation permits only 32 through 64 cells')
    if c.feedback or c.differentiation or np.any(host.fate) or c.signal_partition_noise!=0:
        raise ValueError('Legacy feedback/fate and chemical partition noise must remain disabled')
    if c.division_orientation!='shape' or not c.polarity_enabled:
        raise ValueError('Shape-directed cleavage and diagnostic polarity required')

def spatial_force(tensors, scalars):
    count, n, carry = scalars[:3]
    field = (count, n, n, n)
    shapes = (field, field, field, (count, 3), (count, 3), (count,), (count,), field, field, (2,), field, (2,))
    kinds = (torch.float32, torch.float32, torch.float64, torch.float64, torch.float64,
             torch.float64, torch.float64, torch.float64, torch.float32, torch.int32, torch.float64, torch.int32)
    if len(tensors) != 12 or len(scalars) != 9 or not 32 <= count <= 64 or carry != 1:
        raise ValueError('Invalid fresh-development force request')
    device = tensors[0].device
    if any(not x.is_cuda or x.device != device or not x.is_contiguous() or x.dtype != dtype
           or tuple(x.shape) != shape for x, dtype, shape in zip(tensors, kinds, shapes)):
        raise ValueError('Invalid fresh-development force buffers')
    code = library().fast_force(*[x.data_ptr() for x in tensors], *scalars,
        torch.cuda.current_stream(device).cuda_stream, device.index)
    if code:
        raise RuntimeError('Fresh-development force failed: '+str(code))


def validate_schedule(selected,origin,due):
    if (len(selected)!=32 or len(set(selected))!=32 or list(selected)!=sorted(selected)
            or any(len(a)!=5 or set(a)-{'0','1'} for a in selected)
            or set(due)!=set(selected)):
        raise ValueError('Declare every five-bit starting address in lineage order')
    times=np.array([due[a] for a in selected],dtype=float)
    if not np.isfinite(origin) or not np.isfinite(times).all() or times[0]<=origin or np.any(np.diff(np.sort(times))<=0):
        raise ValueError('Finite distinct due times after entry required')


class ProliferationGpu(FreshRegulatoryGpu):
    numerical_backend=BACKEND

    def __init__(self,host,device='cuda:0',*,_restore=False):
        if not _restore: raise ValueError('Use an explicit accepted fresh checkpoint')
        validate_host(host)
        DevelopmentGpu.__init__(self,host,device,_restore=True)
        self.recorded_divisions=[];self.addresses={0:''}

    def validate_capabilities(self):
        validate_host(self.host)
        if set(self.addresses)!=set(self.ids.tolist()):raise ValueError('Missing living addresses')
        s=self.post_spec
        if s['condition'] not in ('no_division','division') or len(s['selected'])!=32 or len(set(s['selected']))!=32:
            raise ValueError('Explicit whole-generation intervention required')
        if any(self.addresses[int(i)] not in s['selected'] for i in self.host.divisions):
            raise ValueError('An unselected cell started division')
        validate_schedule(s['selected'],s['origin'],s['division_due'])
        allowed=set(s['starting_addresses'])|{a+k for a in s['selected'] for k in '01'}
        if not set(self.addresses.values())<=allowed:raise ValueError('Unexpected later generation')

    @classmethod
    def from_fresh(cls,path,condition,selected,device='cuda:0',*,origin,due):
        validate_schedule(selected,origin,due)
        if condition not in ('no_division','division'):
            raise ValueError('Declare no_division or division')
        sim=FreshRegulatoryGpu.restore(path,device)
        if abs(sim.time-origin)>1e-12 or len(sim.ids)!=32 or sim.host.divisions:
            raise ValueError('Intact quiet 32-cell declared-entry checkpoint required')
        if set(selected)!=set(sim.addresses.values()):
            raise ValueError('Every starting cell must be selected once')
        sim.__class__=cls
        sim.config=replace(sim.config,max_cells=64);sim.host.config=sim.config
        sim.post_spec=dict(condition=condition,selected=list(selected),origin=float(origin),
            starting_addresses=sorted(sim.addresses.values()),source=str(Path(path).resolve()),
            source_sha256=digest(path),division_due={a:float(due[a]) for a in selected})
        sim.host.due[:]=np.inf
        if condition=='division':
            for i,cell in enumerate(sim.ids):
                sim.host.due[i]=sim.post_spec['division_due'][sim.addresses[int(cell)]]
        sim.validate_capabilities()
        return sim

    def divide(self,index,direction=None):
        if self.post_spec['condition']!='division' or self.addresses[int(self.ids[index])] not in self.post_spec['selected']:
            raise ValueError('Only the selected mothers may divide')
        return FreshRegulatoryGpu.divide(self,index,direction)

    def _complete_division(self,*args,**kwargs):
        FreshRegulatoryGpu._complete_division(self,*args,**kwargs)
        self.host.due[-2:]=np.inf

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

