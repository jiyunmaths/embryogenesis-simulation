"""Second progressive cleavage wave with bounded force scratch and saved event geometry."""
import argparse
from dataclasses import replace
from functools import lru_cache
from pathlib import Path
import time
import traceback
from types import FunctionType

import numpy as np
import torch

from embryo import fresh_regulatory_gpu as fresh
from embryo.checkpoint_io import write_npz
from embryo.development_gpu import DevelopmentGpu,ring_force
from embryo.gpu_backend import GpuSimulation
from embryo.proliferation_memory_gpu import WORKSPACE
from embryo.reporting import write_json

from . import zygote_persistence_moving as M
from .zygote_granddaughter_assay import END, schedule
from .zygote_granddaughter_prepare import ROOT,PROTOCOL


BACKEND='entry-cue-64-to-128-tiled-v1'
TILE=16


@lru_cache(maxsize=1)
def provenance():
    return dict(backend=BACKEND,parent=M.provenance(),adapter=M.B.sha(Path(__file__)),
                protocol=M.B.sha(PROTOCOL))


def force_chunks(fn,tensors,scalars):
    count=scalars[0]
    quality,rounding=tensors[9],tensors[11]
    total=torch.zeros((2,2),device=quality.device,dtype=quality.dtype)
    for lo in range(0,count,TILE):
        hi=min(count,lo+TILE)
        part=[t if j in (9,11) else (t[:hi-lo] if j==7 else t[lo:hi]) for j,t in enumerate(tensors)]
        fn(part,(hi-lo,*scalars[1:]))
        total[0]+=quality
        total[1]+=rounding
    quality.copy_(total[0])
    rounding.copy_(total[1])


def quiet_force(tensors,scalars):
    return force_chunks(fresh.spatial_force,tensors,scalars)


def active_force(tensors,scalars):
    return force_chunks(ring_force,tensors,scalars)


# The same timestep code dispatches the same force kernels over independent cell rows.
_candidate=M.speed.Candidate.step.__wrapped__
_tiled_step=FunctionType(_candidate.__code__,dict(_candidate.__globals__,spatial_force=quiet_force,
                                                  ring_force=active_force))


class Wave(M.PersistenceGpu):
    numerical_backend=BACKEND
    step=torch.inference_mode()(_tiled_step)

    def __init__(self,host,device='cuda:0',*,_restore=False):
        DevelopmentGpu.__init__(self,host,device,_restore=_restore)
        self.recorded_divisions=[]
        self.addresses={}

    def _allocate(self):
        for name in WORKSPACE:
            if hasattr(self,name): delattr(self,name)
        torch.cuda.empty_cache()
        n=self.config.grid
        count=len(self.ids)
        chunks=(n**3+255)//256
        self.h=torch.empty_like(self.phi)
        self.shell=torch.empty_like(self.phi)
        self.shell2=torch.empty_like(self.phi,dtype=torch.float64)
        self.occupied=torch.empty_like(self.phi[0])
        self.excluded=torch.empty_like(self.phi)
        self.gamma=torch.empty_like(self.shell2[:TILE])
        self.updated=torch.empty_like(self.phi)
        self.partial=torch.empty((count,8,chunks),device=self.device,dtype=torch.float64)
        self.geometry=self.partial.new_empty((count,7))
        self.union_partial=self.partial.new_empty((10,chunks))
        self.quality=torch.zeros(2,device=self.device,dtype=torch.int32)

    def _complete_division(self,*args,**kwargs):
        # The pre-birth contact measurement still needs shell and geometry.
        for k in ('updated','gamma','h','shell2','excluded','partial'):
            delattr(self,k)
        torch.cuda.empty_cache()
        super()._complete_division(*args,**kwargs)

    def validate_capabilities(self):
        c=self.config
        live=set(self.addresses.values())
        if (not 64<=len(live)<=128 or len(live)!=len(self.ids) or c.max_cells!=128
                or len(live)+len(self.host.divisions)>128 or set(self.ids.tolist())!=set(self.addresses)
                or set(self.post_spec['selected'])!={format(i,'06b') for i in range(64)}
                or any(len(a) not in (6,7) or set(a)-{'0','1'} for a in live)
                or any(self.addresses[i] not in self.post_spec['selected'] for i in self.host.divisions)
                or c.feedback or c.differentiation or c.signal_partition_noise or np.any(self.host.fate)
                or not c.polarity_enabled or c.division_orientation!='shape'
                or any(self.feedback_spec[k] for k in ('cg','ca','chi'))):
            raise ValueError('Invalid second-generation continuation')

    def audit(self):
        values=GpuSimulation.audit(self)
        if (not all(bool(torch.isfinite(piece).all()) for piece in self.phase_carry.split(TILE))
                or not bool(torch.isfinite(self.chemical_correction).all())):
            raise FloatingPointError('Invalid corrections')
        return dict(values,volume_projection_max=self.volume_projection_max)

    @classmethod
    def from_entry(cls,folder,case):
        seed=folder/'t36.npz'
        if M.B.sha(seed)!=M.B.read(folder/'entry.json')['sha256']:raise ValueError('Changed entry')
        sim=M.PersistenceGpu.resume(seed,case)
        if sim.time!=36 or len(sim.ids)!=64 or sim.host.divisions:raise ValueError('Invalid entry')
        sim.__class__=cls
        sim.config=replace(sim.config,max_cells=128)
        sim.host.config=sim.config
        due=schedule()
        sim.post_spec=dict(case=case,condition='division',origin=36.,source=str(seed),selected=sorted(due),
                           starting_addresses=sorted(due),division_due=due)
        sim.host.due[:]=[due[sim.addresses[int(i)]] for i in sim.ids]
        sim._allocate()
        sim.refresh()
        sim.validate_capabilities()
        return sim

    def checkpoint(self,path):
        fn=M.memory.MemoryProliferationGpu.checkpoint
        FunctionType(fn.__code__,dict(fn.__globals__,BACKEND=BACKEND,provenance=provenance))(self,path)

    @classmethod
    def load(cls,path,case):
        fn=M.memory.MemoryProliferationGpu.restore.__func__
        sim=FunctionType(fn.__code__,dict(fn.__globals__,BACKEND=BACKEND,provenance=provenance))(cls,path,'cuda:0')
        sim.frame=M.cleavage_frame('oblique')
        if sim.post_spec['case']!=case:raise ValueError('Wrong timestep')
        return sim


def arrays(timepoint,ids,v,g,q,u,addresses):
    return dict(time=np.array(timepoint),addresses=np.array([addresses[i] for i in ids]),
                v=np.asarray(v),g=np.asarray(g),q=np.asarray(q),u=np.asarray(u))


def sample(sim,folder,i):
    c=M.B.read(M.B.REG)['chemistry']
    s=M.observe(sim,c)
    write_npz(folder/f'sample-{i:03}.npz',dict(time=np.array(sim.time),addresses=np.array(s['addresses']),
              v=np.array(s['volumes']),g=np.array(s['conductance']),q=np.array(s['q']),u=np.array(s['u']),
              sham_NGF=np.asarray(s['paths']['2']['concentrations'])[[0,4]],
              boundary=np.array(s['boundary_occupancy']),quality=np.array(str(sim.audit()))),compression=1)


def run(case):
    folder=ROOT/case
    geo=folder/'geometry'
    geo.mkdir(parents=True,exist_ok=True)
    if (geo/'complete.json').is_file():return
    path=folder/'wave-latest.npz'
    sim=Wave.load(path,case) if path.exists() else Wave.from_entry(folder,case)
    names={int(i):a for i,a in sim.addresses.items()}
    records=[]
    if sim.time==36:
        sample(sim,geo,0)
        records=['sample-000.npz']
    else:
        until=round((sim.time-36)/.075)
        for i in range(until+1):
            records.append(f'sample-{i:03}.npz')
        for e in sim.event_audits:
            if e['time']>36:
                records.extend([f"birth-{e['parent_address']}-{k}.npz" for k in (0,1)])
        # Events at a sample time precede that recorded post-event sample.
        def order(name):
            with np.load(geo/name) as z:
                return (float(z['time']),len(z['v']),name.startswith('sample'))
        records.sort(key=order)
    every=round(.075/sim.config.dt)
    start=round(36/sim.config.dt)
    for step in range(sim.step_number+1,round(END/sim.config.dt)+1):
        last=len(sim.event_audits)
        sim.step()
        for i in range(last,len(sim.event_audits)):
            e=sim.event_audits[i]
            M.event_gate(e)
            re=next(r for r in reversed(sim.regulatory.events) if r['parent']==e['parent'])
            idx=next(j for j in range(len(sim.native_epochs)-2,-1,-1)
                     if sim.native_epochs[j][-1][1]==re['ids_before'])
            names.update(zip(e['children'],e['child_addresses'],strict=True))
            for k,(epoch,when) in enumerate(((sim.native_epochs[idx][-1],'before'),(sim.native_epochs[idx+1][0],'after'))):
                t,ids,v,g=epoch
                if t!=e['time'] or ids!=re['ids_'+when]:raise ValueError('Misaligned native birth')
                out=arrays(t,ids,v,g,re['q_'+when],re['u_'+when],names)
                if k:out['transfer']=np.array(re['transfer'])
                name=f"birth-{e['parent_address']}-{k}.npz"
                write_npz(geo/name,out,compression=1)
                records.append(name)
        if (step-start)%every==0:
            i=(step-start)//every
            sample(sim,geo,i)
            records.append(f'sample-{i:03}.npz')
            write_json(folder/'wave-progress.json',dict(time=sim.time,cells=len(sim.ids),births=len(sim.ids)-64))
            if i%40==0 and sim.time<END:sim.checkpoint(path)
    if len(sim.ids)!=128 or sim.host.divisions or len(records)!=161+128:
        raise ValueError('Incomplete 128-cell endpoint')
    write_json(geo/'complete.json',dict(time=END,cells=len(sim.ids),births=64,records=records,
                                       provenance=provenance()))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('case',choices=M.CASES)
    args=p.parse_args()
    try:run(args.case)
    except Exception:
        write_json(ROOT/args.case/'wave-failure.json',dict(traceback=traceback.format_exc(),ended=M.B.now()))
        raise
