"""Explicit lossless checkpoints for the opt-in regulatory mechanics adapter.

Numerical step implementations are inherited unchanged. Legacy inheritance and
visualization files cannot be interpreted as regulatory restart checkpoints.
"""
from dataclasses import asdict
from functools import lru_cache
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import torch

from .checkpoint_io import write_npz
from .compensated_moving import validate_correction
from .development_gpu import DevelopmentGpu, METHOD, SCHEMA
from .inheritance_gpu import provenance as inheritance_provenance
from .regulatory_feedback_gpu import RegulatoryFeedbackGpu
from .regulatory_torch import OnlineRegulatoryState

BACKEND='regulatory-feedback-checkpoint-v1'
REG_SCHEMA=1
STATS=('max_budget_error','max_event_error','max_birth_log','max_volume_adjustment','max_substeps')
ARRAYS=('v','g','q','u','initial_ligand')
PATH_ARRAYS=('amounts','corrections','budgets','budget_corrections')


def digest(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


@lru_cache(maxsize=1)
def provenance():
    files=('regulatory_checkpoint.py','regulatory_feedback_gpu.py','regulatory_online_gpu.py',
           'regulatory_torch.py','geometry_recording.py','checkpoint_io.py')
    return dict(backend=BACKEND,inheritance=inheritance_provenance(),
                files={f:digest(Path(__file__).with_name(f)) for f in files})


def pack_regulation(r):
    out={f'reg_{k}':getattr(r,k).detach().cpu().numpy().copy() for k in ARRAYS}
    for k in PATH_ARRAYS:
        for parts in (1,2):out[f'reg_{k}_{parts}']=getattr(r,k)[parts].detach().cpu().numpy().copy()
    out['reg_metadata']=np.array(json.dumps(dict(schema=REG_SCHEMA,time=r.time,ids=r.ids,config=r.c,
        statistics={k:getattr(r,k) for k in STATS},events=r.events)))
    return out


def unpack_regulation(data,device):
    required={'reg_metadata'}|{f'reg_{k}' for k in ARRAYS}|{f'reg_{k}_{parts}' for k in PATH_ARRAYS for parts in (1,2)}
    if not required<=set(data):raise ValueError('Incomplete mandatory regulatory state')
    m=json.loads(str(data['reg_metadata']))
    if m['schema']!=REG_SCHEMA:raise ValueError('Unsupported regulatory schema')
    ids=m['ids'];n=len(ids)
    if (not ids or any(type(i)!=int for i in ids) or len(set(ids))!=n or
            not math.isfinite(m['time']) or m['time']<0):raise ValueError('Invalid regulatory clock/IDs')
    r=OnlineRegulatoryState.__new__(OnlineRegulatoryState)
    r.time,r.ids,r.c,r.events=m['time'],ids,m['config'],m['events']
    def tensor(key,shape,positive=False,nonnegative=False):
        x=np.asarray(data[key])
        if x.dtype!=np.float64 or x.shape!=shape or not np.isfinite(x).all():raise ValueError('Invalid '+key)
        if positive and np.any(x<=0) or nonnegative and np.any(x<0):raise ValueError('Invalid sign in '+key)
        return torch.as_tensor(x.copy(),device=device)
    batch=np.asarray(data['reg_amounts_2']).shape
    if len(batch)!=3 or batch[0]<1 or batch[1:]!=(3,n):raise ValueError('Invalid regulatory batch')
    for k in ('v','q','u'):setattr(r,k,tensor(f'reg_{k}',(n,),positive=k=='v',nonnegative=True))
    r.g=tensor('reg_g',(n,n),nonnegative=True)
    if not torch.equal(r.g,r.g.T) or bool(r.g.diagonal().any()):raise ValueError('Invalid symmetric conductances')
    r.initial_ligand=tensor('reg_initial_ligand',(batch[0],),positive=True)
    for k in PATH_ARRAYS:
        shape=batch if k in ('amounts','corrections') else (batch[0],3)
        setattr(r,k,{parts:tensor(f'reg_{k}_{parts}',shape,positive=k=='amounts',nonnegative=k=='budgets') for parts in (1,2)})
    for k in STATS:
        value=m['statistics'][k]
        if not math.isfinite(value) or value<0 or (k=='max_substeps' and type(value)!=int):raise ValueError('Invalid regulatory statistic')
        setattr(r,k,value)
    r.model(r.v,r.g)  # Validate kinetic parameters and capacities without initializing or discarding any state.
    for parts in (1,2):
        for state,correction in ((r.amounts[parts],r.corrections[parts]),(r.budgets[parts],r.budget_corrections[parts])):
            x,e=state.cpu().numpy(),correction.cpu().numpy()
            if np.any(abs(e)>2*np.spacing(x)):raise ValueError('Invalid retained regulatory correction')
        production,bulk,uptake=r.budgets[parts].unbind(-1)
        residual=r.amounts[parts][:,2].sum(-1)-r.initial_ligand-production+bulk+uptake
        scale=torch.maximum(torch.ones_like(production),torch.maximum(r.initial_ligand.abs(),torch.maximum(production.abs(),bulk.abs()+uptake.abs())))
        if float((residual.abs()/scale).max())>1e-10:raise ValueError('Invalid retained ligand budget')
    return r


def pack_native(epochs):
    out={}
    for i,epoch in enumerate(epochs):
        if not epoch:raise ValueError('Empty native geometry epoch')
        out[f'native_times_{i}']=np.array([e[0] for e in epoch])
        out[f'native_ids_{i}']=np.array(epoch[0][1],dtype=np.int64)
        if any(e[1]!=epoch[0][1] for e in epoch):raise ValueError('Mixed native epoch IDs')
        out[f'native_v_{i}']=np.array([e[2] for e in epoch])
        out[f'native_g_{i}']=np.array([e[3] for e in epoch])
    return out


def unpack_native(data,count,r):
    if type(count)!=int or count<1 or count!=len(r.events)+1:raise ValueError('Invalid native epoch count')
    epochs=[]
    for i in range(count):
        t,ids,v,g=(np.asarray(data[f'native_{key}_{i}']) for key in ('times','ids','v','g'))
        n=len(ids)
        if (ids.dtype!=np.int64 or len(set(ids.tolist()))!=n or t.ndim!=1 or len(t)<1 or
                t.dtype!=np.float64 or not np.isfinite(t).all() or np.any(np.diff(t)<=0) or
                v.dtype!=np.float64 or v.shape!=(len(t),n) or not np.isfinite(v).all() or np.any(v<=0) or
                g.dtype!=np.float64 or g.shape!=(len(t),n,n) or not np.isfinite(g).all() or np.any(g<0) or
                not np.array_equal(g,g.transpose(0,2,1)) or np.any(np.diagonal(g,axis1=1,axis2=2))):
            raise ValueError('Invalid native geometry epoch')
        if i and t[0]!=epochs[-1][-1][0]:raise ValueError('Disconnected native epochs')
        if i and (r.events[i-1]['ids_after']!=ids.tolist() or r.events[i-1]['time']!=t[0]):raise ValueError('Native event mismatch')
        if i<len(r.events) and (r.events[i]['ids_before']!=ids.tolist() or r.events[i]['time']!=t[-1]):raise ValueError('Native event mismatch')
        epochs.append([(float(t[j]),ids.tolist(),v[j].copy(),g[j].copy()) for j in range(len(t))])
    last=epochs[-1][-1]
    if last[0]!=r.time or last[1]!=r.ids or not np.array_equal(last[2],r.v.cpu()) or not np.array_equal(last[3],r.g.cpu()):
        raise ValueError('Native history does not end at regulatory state')
    return epochs


class CheckpointRegulatoryGpu(RegulatoryFeedbackGpu):
    numerical_backend=BACKEND

    @classmethod
    def from_inheritance(cls,path,device='cuda:0'):
        """Explicitly convert a qualified parent start, without a numerical step."""
        source=RegulatoryFeedbackGpu.restore(path,device)
        sim=cls.__new__(cls);sim.__dict__.update(source.__dict__)
        return sim

    def checkpoint(self,path):
        if not hasattr(self,'feedback_spec') or self.original_spatial:raise ValueError('Explicit optimized regulatory feedback required')
        self.validate_capabilities();r=self.regulatory;h=self.host
        if r.time!=self.time or r.ids!=self.ids.tolist():raise ValueError('Checkpoint must follow a completed coupled step')
        meta=dict(config=asdict(self.config),time=self.time,step_number=self.step_number,next_id=h.next_id,
            initial_volume=h.initial_volume,lineage=h.lineage,rng=h.rng.bit_generator.state,
            fate_rng=h.fate_rng.bit_generator.state,signal_rng=h.signal_rng.bit_generator.state,schema_version=3,
            divisions=h.divisions,graph_events=h.graph_events,volume_projection_max=self.volume_projection_max,
            clipped_fraction=self.clipped_fraction)
        out={k:getattr(self,k).detach().cpu().numpy() for k in ('phi','target','activator','inhibitor','polarity','phase_carry','rounding','chemical_correction','quality')}
        validate_correction(np.stack((out['activator'],out['inhibitor'])),out['chemical_correction'])
        out.update(ids=self.ids.copy(),parents=h.parents.copy(),due=h.due.copy(),fate=h.fate.copy(),
            metadata=np.array(json.dumps(meta)),attribute_mode=np.array(h.attribute_mode),attribute_schema=np.array(1),
            precision_arm=np.array('phase_carry'),chemical_method=np.array(METHOD),development_schema=np.array(SCHEMA),
            event_audits=np.array(json.dumps(self.event_audits)),numerical_backend=np.array(BACKEND),
            backend_provenance=np.array(json.dumps(provenance())),backend_origin=np.array(json.dumps(self.backend_origin)),
            inheritance_pilot=np.array(json.dumps(self.pilot)),reg_checkpoint_schema=np.array(REG_SCHEMA),
            feedback_spec=np.array(json.dumps(self.feedback_spec)),recorded_divisions=np.array(json.dumps(self.recorded_divisions)),
            native_epoch_count=np.array(len(self.native_epochs)),
            diagnostic_state=np.array(json.dumps(dict(dilution_amount_error=self.dilution_amount_error,
                dilution_error=float(getattr(self,'_dilution_error',0.)),volume_projection_max=self.volume_projection_max,
                clipped_fraction=self.clipped_fraction))))
        out.update(pack_regulation(r));out.update(pack_native(self.native_epochs))
        write_npz(path,out,compression=1)

    @classmethod
    def restore(cls,path,device='cuda:0'):
        with np.load(path,allow_pickle=False) as z:
            if str(z.get('numerical_backend',''))!=BACKEND or int(z.get('reg_checkpoint_schema',-1))!=REG_SCHEMA:
                raise ValueError('Explicit complete regulatory checkpoint required; diagnostic/parent files are not restart states')
            if json.loads(str(z['backend_provenance']))!=provenance():raise ValueError('Regulatory checkpoint provenance mismatch')
            # Decode and validate the small state before allocating full GPU arrays.
            r=unpack_regulation(z,'cpu');native=unpack_native(z,int(z['native_epoch_count']),r)
            m=json.loads(str(z['metadata']))
            if r.time!=m['time'] or r.ids!=z['ids'].tolist():raise ValueError('Regulatory/mechanical state mismatch')
            feedback=json.loads(str(z['feedback_spec']));recorded=json.loads(str(z['recorded_divisions']))
            origin=json.loads(str(z['backend_origin']));pilot=json.loads(str(z['inheritance_pilot']))
            diagnostic=json.loads(str(z['diagnostic_state']));quality=z['quality'].copy()
            if quality.dtype!=np.int32 or quality.shape!=(2,) or np.any(quality<0):raise ValueError('Invalid checkpoint quality counters')
            if any(not math.isfinite(v) or v<0 for v in diagnostic.values()):raise ValueError('Invalid checkpoint diagnostics')
        sim=DevelopmentGpu.restore.__func__(cls,path,device)
        sim.backend_origin,sim.pilot=origin,pilot
        for k in ARRAYS:setattr(r,k,getattr(r,k).to(sim.device))
        for k in PATH_ARRAYS:setattr(r,k,{parts:x.to(sim.device) for parts,x in getattr(r,k).items()})
        sim.regulatory=r;sim.native_epochs=native;sim.recorded_divisions=recorded
        sim.attach_feedback(feedback)
        v,g=sim.regulatory_geometry()
        if not torch.equal(v,r.v) or not torch.equal(g,r.g):raise ValueError('Checkpoint geometry reconstruction differs')
        sim.quality.copy_(torch.as_tensor(quality,device=sim.device))
        for k in ('dilution_amount_error','volume_projection_max','clipped_fraction'):setattr(sim,k,diagnostic[k])
        sim._dilution_error=torch.tensor(diagnostic['dilution_error'],dtype=torch.float64,device=sim.device)
        return sim
