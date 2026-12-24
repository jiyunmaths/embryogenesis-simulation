"""Generate new moving zygote histories with a one-time spatial N cue."""
import argparse
from dataclasses import asdict, replace
from functools import lru_cache
from pathlib import Path
import time
import traceback
from types import FunctionType

import numpy as np
import torch

from embryo import proliferation_memory_gpu as memory
from embryo.compensated_chemistry import torch_add
from embryo.development_gpu import occupancy64
from embryo.fresh_regulatory_assays import event_gate, observe, save_native
from embryo.fresh_regulatory_gpu import FreshRegulatoryGpu, lineage_draws
from embryo.model import Config
from embryo.proliferation_assays import schedule
from embryo.regulatory_torch import OnlineRegulatoryState
from embryo.reporting import write_json
from . import entry_cue as E
from . import zygote_common_input_continuous as continuous
from .zygote_cue_mixing import mixed_projections


HISTORIES = (1301,1302,1303)
ARMS = ('zero','plus','minus')
DT, SNAPSHOT, SAMPLE = .000234375, .009375, .075
STAGE, END = 24., 31.5
AMPLITUDE, MIXING = .05, 8.
ROOT = E.STUDIES.parent/'benchmarks/fresh-spatial-cue-inheritance-v1'
PROTOCOL = E.REPO/'docs/fresh_spatial_cue_inheritance_protocol.md'
BACKEND = 'fresh-spatial-cue-inheritance-v1'


@lru_cache(maxsize=1)
def provenance():
    return dict(backend=BACKEND, parent=continuous.provenance(), code_sha256=E.sha(Path(__file__)),
                protocol_sha256=E.sha(PROTOCOL))


def occupancy(sim, index):
    return occupancy64(sim.phi[index].double()+sim.phase_carry[index]).cpu().numpy()


def projected_cues(initial, daughters, xyz, axis, dx, birth):
    """Map laboratory-frame patches to material slices of the actual cleavage axis."""
    fields = []
    for sign in (1,-1):
        patch = np.exp(-((xyz[0]-sign*.6)**2+xyz[1]**2+xyz[2]**2)/(2*.2**2))
        mean = np.sum(initial*patch)/initial.sum()
        fields.append(initial*(patch-mean))
    projected_axis = np.einsum('d,dijk->ijk',axis,xyz).ravel()
    offset = projected_axis.min()
    results = []
    for subdivision in (4,8):
        bins = np.floor((projected_axis-offset)*subdivision/dx).astype(np.int64)
        def slices(field):
            return np.bincount(bins,weights=field.ravel())
        mass = slices(initial)
        d0,d1 = [slices(f) for f in daughters]
        results.append([mixed_projections(mass,slices(cue),d0,d1,birth)[MIXING] for cue in fields])
    return np.asarray(results)


class FreshWave(continuous.DelayedWave):
    numerical_backend = BACKEND

    def __init__(self,host,device='cuda:0',*,_restore=False):
        parent = FreshRegulatoryGpu if host.config.max_cells==32 else memory.MemoryProliferationGpu
        parent.__init__(self,host,device,_restore=_restore)

    def validate_capabilities(self):
        if self.config.max_cells==32:
            FreshRegulatoryGpu.validate_capabilities(self)
        else:
            super().validate_capabilities()

    def divide(self,index,direction=None):
        if self.config.max_cells==32:
            return FreshRegulatoryGpu.divide(self,index,direction)
        return super().divide(index,direction)

    def _record_native(self):
        epoch = self.native_epochs[-1]
        due = self.capture_event or not epoch or self.step_number%round(SNAPSHOT/self.config.dt)==0
        if due and (not epoch or epoch[-1][0]!=self.regulatory.time):
            FreshRegulatoryGpu._record_native(self)

    def _complete_division(self,*args,**kwargs):
        parent = int(self.ids[args[0]])
        first = not self.event_audits
        if first:
            axis = np.asarray(self.host.divisions[parent]['axis'])
        super()._complete_division(*args,**kwargs)
        if self.config.max_cells==32:
            for i,cell in enumerate(self.ids[-2:],len(self.ids)-2):
                cycle,_ = lineage_draws(self.config.seed,self.addresses[int(cell)],
                                        self.config.division_interval,self.config.cycle_jitter)
                self.host.due[i] = self.time+cycle
        if first:
            self._apply_spatial_cue(axis)

    def _apply_spatial_cue(self,axis):
        ids = self.event_audits[0]['children']
        slots = [self.ids.tolist().index(cell) for cell in ids]
        daughters = [occupancy(self,i) for i in slots]
        projection = projected_cues(self.initial_occupancy,daughters,self.xyz.cpu().numpy(),
                                    axis,self.dx,self.time)
        r = self.regulatory
        delta = projection[1,:,0]*AMPLITUDE*self.fresh_spec['initial_N']
        before = r.amounts[2][0,0].cpu().numpy()
        residuals = []
        for k in (1,2):
            a,e = r.amounts[k],r.corrections[k]
            totals = a[:,0].sum(-1).clone()
            inc = torch.zeros_like(a[1:,0])
            inc[:,slots] = torch.as_tensor(np.column_stack((delta,-delta)),device=self.device)
            a[1:,0],e[1:,0] = torch_add(a[1:,0],e[1:,0],inc)
            residuals.append(float((a[:,0].sum(-1)-totals).abs().max()))
        r.audit()
        bin_error = float(np.max(abs(projection[1,:,0]-projection[0,:,0]))*
                          AMPLITUDE*self.fresh_spec['initial_N']/before.mean())
        if max(residuals)>1e-14 or projection[:,:,1].max()>1e-8 or projection[:,:,2].max()>1e-6:
            raise FloatingPointError('Spatial projection or cue amount failed numerical checks')
        self.fresh_spec['cue'] = dict(time=self.time,axis=axis.tolist(),ids=ids,delta_child0=delta.tolist(),
                     inherited_dose=(delta/before.mean()).tolist(),bin_error=bin_error,
                     cosine_error=float(projection[:,:,1].max()),
                     finite_volume_error=float(projection[:,:,2].max()),amount_residual=max(residuals))
        del self.initial_occupancy

    def checkpoint(self,path):
        fn = memory.MemoryProliferationGpu.checkpoint
        FunctionType(fn.__code__,dict(fn.__globals__,BACKEND=BACKEND,provenance=provenance))(self,path)

    @classmethod
    def restore(cls,path):
        fn = memory.MemoryProliferationGpu.restore.__func__
        return FunctionType(fn.__code__,dict(fn.__globals__,BACKEND=BACKEND,
                            provenance=provenance))(cls,path,'cuda:0')


def start(seed):
    source = E.R.read(E.STUDIES/'fresh-regulatory-pilot'/'protocol.json')
    cfg = dict(source['jobs'][0]['mechanical_config'],seed=seed,dt=DT,steps=round(END/DT))
    cfg = Config(**cfg)
    sim = FreshRegulatoryGpu.fresh(cfg,E.chemistry(),dict(cg=0.,ca=0.,chi=0.))
    sim.__class__ = FreshWave
    sim._allocate()
    sim.refresh()
    y = sim.regulatory.concentrations(2)
    v,g = sim.regulatory_geometry()
    sim.regulatory = OnlineRegulatoryState(0.,sim.ids.tolist(),v,g,y.repeat(3,1,1),E.chemistry())
    sim.native_epochs = [[]]
    sim._record_native()
    sim.initial_occupancy = occupancy(sim,0)
    sim.fresh_spec.update(initial_N=float(sim.regulatory.amounts[2][0,0,0]),cue=None)
    sim.post_spec = dict(stage='zygote_to_32')
    return sim


def schedule_daughters(sim):
    selected = [f'{j:05b}' for j in range(32)]
    if set(sim.addresses.values())!=set(selected) or sim.host.divisions or len(sim.event_audits)!=31:
        raise ValueError('32-cell developmental stage lacks a complete cleavage tree')
    due = schedule(selected,first=24.15,spacing=.1,seed=1301064)
    sim.config = sim.host.config = replace(sim.config,max_cells=64)
    sim.post_spec = dict(condition='division', selected=selected, origin=STAGE,
                         starting_addresses=selected, division_due=due)
    sim.host.due[:] = [due[sim.addresses[int(cell)]] for cell in sim.ids]
    sim.validate_capabilities()


def save_labels(sim,folder):
    row = observe(sim,E.chemistry())
    quality = sim.audit()
    if quality['max_volume_error']>=.05 or quality['min_radius']<4:
        raise FloatingPointError(f'Mechanical quality failed at {sim.time}: {quality}')
    a,b = [np.array(row['paths'][str(j)]['concentrations']) for j in (1,2)]
    error = float(abs(np.log(a/b)).max())
    if error>=.001:
        raise FloatingPointError(f'Online chemistry refinement failed at {sim.time}: {error}')
    write_json(folder/'observations'/f'{sim.step_number:06d}.json',dict(
        time=sim.time, ids=row['ids'], addresses=row['addresses'], volumes=row['volumes'],
        concentrations=b, max_online_log=error, quality=quality,
        boundary=row['boundary_occupancy']))


@torch.inference_mode()
def run(seed):
    folder = ROOT/f'h{seed}'
    folder.mkdir(parents=True,exist_ok=True)
    (folder/'observations').mkdir(exist_ok=True)
    if (folder/'complete.json').exists():
        return
    checkpoint = folder/'latest.npz'
    sim = FreshWave.restore(checkpoint) if checkpoint.exists() else start(seed)
    if sim.config.seed!=seed or sim.config.dt!=DT:
        raise ValueError('Wrong fresh history or mechanical clock')
    completed = len(sim.event_audits)
    if sim.step_number==0:
        save_labels(sim,folder)
        write_json(folder/'entry.json',dict(seed=seed,cells=1,time=0,config=asdict(sim.config),
                   backend=provenance(),device=torch.cuda.get_device_name()))
    last = 0.
    for k in range(sim.step_number+1,round(END/DT)+1):
        sim.step()
        new = sim.event_audits[completed:]
        for event in new:
            event_gate(event)
        completed = len(sim.event_audits)
        if completed==1 and new:
            write_json(folder/'cue.json',sim.fresh_spec['cue'])
        if k%round(SAMPLE/DT)==0 or new or k==round(STAGE/DT):
            save_labels(sim,folder)
        if k==round(STAGE/DT):
            schedule_daughters(sim)
        if k%round(3/DT)==0 and sim.fresh_spec['cue'] is not None:
            sim.checkpoint(checkpoint)
        if time.monotonic()-last>=30 or k==round(END/DT):
            write_json(folder/'progress.json',dict(time=sim.time,cells=len(sim.ids),births=completed,
                       rings=len(sim.host.divisions),step=k))
            print(seed,round(sim.time,6),len(sim.ids),flush=True)
            last = time.monotonic()
    if completed!=63 or len(sim.ids)!=64 or set(sim.addresses.values())!={f'{i:06b}' for i in range(64)}:
        raise ValueError('Incomplete final division wave')
    save_native(folder,sim)
    write_json(folder/'events.json',sim.regulatory.events)
    write_json(folder/'mechanical-events.json',sim.event_audits)
    write_json(folder/'complete.json',dict(seed=seed,time=sim.time,births=completed,cells=len(sim.ids),
               cue=sim.fresh_spec['cue'],backend=provenance(),budget=sim.regulatory.max_budget_error))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('seeds',type=int,choices=HISTORIES,nargs='+')
    args = parser.parse_args()
    torch.set_num_threads(1)
    for seed in args.seeds:
        try:
            run(seed)
        except Exception:
            write_json(ROOT/f'h{seed}'/'failure.json',dict(traceback=traceback.format_exc()))
            raise
