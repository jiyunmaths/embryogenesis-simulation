"""Remove living phase fields and follow the surviving tissue through cleavage."""
import argparse
from dataclasses import replace
from functools import lru_cache
from pathlib import Path
from types import FunctionType
import time
import traceback

import numpy as np
import torch

from embryo.development_gpu import DevelopmentGpu
from embryo.fresh_regulatory_assays import event_gate, observe, save_native
from embryo.proliferation_gpu import validate_schedule
from embryo.regulatory_online_gpu import OnlineRegulatoryInheritanceGpu
from embryo.regulatory_torch import OnlineRegulatoryState
from . import fresh_live_ablation_prefix as pilot


E, OUT, wave, holdout = pilot.E, pilot.OUT, pilot.wave, pilot.holdout
depletion = holdout.holdout.depletion
formation = depletion.formation
BACKEND = 'fresh-live-ablation-v1'


@lru_cache(maxsize=1)
def provenance():
    return dict(backend=BACKEND,parent=wave.provenance(),code=E.sha(Path(__file__)),
                protocol=E.sha(pilot.PROTOCOL))


def force_record(sim):
    if not sim.native_epochs[-1] or sim.native_epochs[-1][-1][0]!=sim.time:
        OnlineRegulatoryInheritanceGpu._record_native(sim)


class AblationWave(wave.FreshWave):
    numerical_backend = BACKEND

    def __init__(self,host,device='cuda:0',*,_restore=False):
        DevelopmentGpu.__init__(self,host,device,_restore=_restore)
        self.recorded_divisions = []

    def validate_capabilities(self):
        s,c = self.post_spec,self.config
        survivors = set(self.addresses.values())
        if (c.max_cells!=64 or not 30<=len(self.ids)<=60 or len(self.ids)+len(self.host.divisions)>60
                or c.feedback or c.differentiation or np.any(self.host.fate) or c.signal_partition_noise!=0
                or c.division_orientation!='shape' or not c.polarity_enabled
                or set(self.addresses)!=set(self.ids.tolist()) or s['condition']!='division'):
            raise ValueError('Invalid live-ablation mechanical state')
        allowed = set(s['starting_addresses'])|{a+b for a in s['starting_addresses'] for b in '01'}
        if not survivors<=allowed or any(self.addresses[k] not in s['starting_addresses'] for k in self.host.divisions):
            raise ValueError('An ablated lineage or unscheduled division appeared')

    def checkpoint(self,path):
        force_record(self)
        fn = wave.memory.MemoryProliferationGpu.checkpoint
        FunctionType(fn.__code__,dict(fn.__globals__,BACKEND=BACKEND,provenance=provenance))(self,path)

    @classmethod
    def restore(cls,path):
        fn = wave.memory.MemoryProliferationGpu.restore.__func__
        restore = FunctionType(fn.__code__,dict(fn.__globals__,BACKEND=BACKEND,provenance=provenance))
        return restore(cls,path,'cuda:0')


@torch.inference_mode()
def excise(sim, targets, amounts):
    """Apply a two-cell sink to the mechanical state and all chemical amounts."""
    addresses = [sim.addresses[int(k)] for k in sim.ids]
    if (len(addresses)!=32 or len(sim.event_audits)!=31 or sim.host.divisions
            or len(set(targets))!=2 or not set(targets)<=set(addresses)
            or any(sim.feedback_spec[k]!=0. for k in ('cg','ca','chi'))):
        raise ValueError('A quiet, feedback-off 32-cell start and two live targets are required')
    keep = np.array([a not in targets for a in addresses])
    slots = torch.as_tensor(np.flatnonzero(keep),device=sim.device)
    cut = torch.as_tensor(np.flatnonzero(~keep),device=sim.device)
    core = torch.any(sim.phi.index_select(0,cut)>=.5,dim=0)
    if not core.any():
        raise ValueError('Targets have no resolved core')
    old = sim.regulatory
    old_amounts = torch.as_tensor(amounts,dtype=torch.float64,device=sim.device)
    remaining = old_amounts.index_select(1,slots).contiguous()
    discarded = old_amounts.index_select(1,cut).sum(1)
    torch.testing.assert_close(old_amounts.sum(1),remaining.sum(1)+discarded,atol=1.e-12,rtol=0.)
    for name in ('phi','phase_carry','activator','inhibitor','polarity','target'):
        setattr(sim,name,getattr(sim,name).index_select(0,slots))
    sim.chemical_correction = sim.chemical_correction.index_select(1,slots)
    sim.ids = sim.ids[keep]
    host = sim.host
    for name in ('parents','fate'):
        setattr(host,name,getattr(host,name)[keep].copy())
    host.ids = sim.ids.copy()
    sim.addresses = {int(k):a for k,a in sim.addresses.items() if a not in targets}
    selected = sorted(addresses)
    due = wave.schedule(selected,first=24.15,spacing=.1,seed=1301064)
    validate_schedule(selected,wave.STAGE,due)
    host.due = np.array([due[sim.addresses[int(k)]] for k in sim.ids])
    sim.config = host.config = replace(sim.config,max_cells=64)
    sim.post_spec = dict(condition='division',selected=selected,origin=wave.STAGE,
                         starting_addresses=sorted(sim.addresses.values()),division_due=due)
    sim.__class__ = AblationWave
    sim._allocate()
    sim.refresh()
    v,g = sim.regulatory_geometry()
    torch.testing.assert_close(v,old.v.index_select(0,slots),atol=1.e-11,rtol=1.e-10)
    scale = torch.stack((v,v,old.c['eta']*v))
    r = OnlineRegulatoryState(sim.time,sim.ids.tolist(),v,g,(remaining/scale)[None],old.c)
    r.amounts = {k:remaining[None].clone() for k in (1,2)}
    r.initial_ligand = remaining[2].sum().reshape(1).clone()
    r.q,r.u = (getattr(old,k).index_select(0,slots) for k in ('q','u'))
    r.model(v,g)
    r.audit()
    sim.regulatory = r
    sim.native_epochs = [[]]
    force_record(sim)
    sim.validate_capabilities()
    return core,dict(time=sim.time,targets=targets,removed_amounts=discarded.cpu().numpy(),
                     removed_volume=float(old.v.index_select(0,cut).sum()),
                     removed_q=float(old.q.index_select(0,cut).sum()),removed_u=float(old.u.index_select(0,cut).sum()),
                     survivors=[sim.addresses[int(k)] for k in sim.ids],
                     start_amounts=remaining.cpu().numpy(),q=r.q.cpu().numpy(),u=r.u.cpu().numpy())


def save(sim,folder,core):
    row = observe(sim,E.chemistry())
    quality = sim.audit()
    if quality['max_volume_error']>=.05 or quality['min_radius']<4:
        raise FloatingPointError(f'Live-removal mechanics exceeded the original quality limits at {sim.time}')
    coarse,fine = (np.asarray(row['paths'][str(k)]['concentrations']) for k in (1,2))
    error = float(abs(np.log(coarse/fine)).max())
    if error>=.001:
        raise FloatingPointError(f'Online chemistry refinement failed at {sim.time}')
    occupied = float((sim.phi[:,core]>=.5).any(0).double().mean())
    result = dict(time=sim.time,addresses=row['addresses'],ids=row['ids'],volumes=row['volumes'],
                  concentrations=fine,conductance=row['conductance'],
                  vacated_core_reoccupied=occupied,quality=quality,online_log_error=error,
                  boundary=row['boundary_occupancy'],budget=sim.regulatory.max_budget_error)
    E.write_json(folder/'observations'/f'{sim.step_number:06d}.json',result)
    return result


@torch.inference_mode()
def run(case):
    history,cue,bit,arm = case
    row = pilot.selection(case)
    folder = OUT/f'h{history}'/f'{cue}-l{bit}-{arm}'
    (folder/'observations').mkdir(parents=True,exist_ok=True)
    registry = E.R.read(OUT/'registration.json')
    if any(E.sha(Path(p))!=h for p,h in registry['sources'].items()):
        raise ValueError('Registered intervention inputs changed')
    checkpoint = folder/'latest.npz'
    if (folder/'complete.json').exists():
        return
    if checkpoint.exists():
        sim = AblationWave.restore(checkpoint)
        core = torch.as_tensor(np.load(folder/'target-core.npy'),device=sim.device)
        removed = E.R.read(folder/'removal.json')
    else:
        step = round(row['time']/wave.DT)
        path = pilot.prefix_path(history,step)
        sim = wave.FreshWave.restore(path)
        archived, snapshots, _, _ = holdout.replay(history,.0009375)
        sample = snapshots[row['tick']]
        if abs(sim.time-sample['time'])>1.e-12 or [sim.addresses[int(k)] for k in sim.ids]!=sample['addresses']:
            raise ValueError('Live prefix did not reconstruct the selected intervention clock and addresses')
        np.testing.assert_allclose(sim.regulatory.v.cpu(),sample['volumes'],atol=1.e-12,rtol=1.e-9)
        np.testing.assert_allclose(sim.regulatory.g.cpu(),sample['conductance'],atol=1.e-12,rtol=1.e-9)
        for key in ('q','u'):
            np.testing.assert_allclose(getattr(sim.regulatory,key).cpu(),archived.events[30][f'{key}_after'],
                                       atol=1.e-12,rtol=1.e-9)
        amount = sample['amounts'][:,:,depletion.CUES.index(cue)]
        core,removed = excise(sim,row['targets'],amount)
        np.save(folder/'target-core.npy',core.cpu().numpy())
        removed.update(case=case,source_checkpoint=str(path),source_sha256=E.sha(path),backend=provenance())
        E.write_json(folder/'removal.json',removed)
        save(sim,folder,core)
        sim.checkpoint(checkpoint)
    checked = len(sim.event_audits)
    last = 0.
    for step in range(sim.step_number+1,round(wave.END/wave.DT)+1):
        sim.step()
        births = sim.event_audits[checked:]
        for event in births:
            event_gate(event)
        if births or step%round(wave.SAMPLE/wave.DT)==0:
            save(sim,folder,core)
        if births and checked==31:
            sim.checkpoint(checkpoint)
            E.write_json(folder/'first-birth-qualified.json',dict(time=sim.time,
                         children=sum(len(e['children']) for e in births),cells=len(sim.ids)))
        elif step%round(1.5/wave.DT)==0:
            sim.checkpoint(checkpoint)
        checked = len(sim.event_audits)
        if time.monotonic()-last>=30 or sim.time==wave.END:
            E.write_json(folder/'progress.json',dict(time=sim.time,cells=len(sim.ids),
                         surviving_births=checked-31,end=wave.END))
            print(history,arm,sim.time,len(sim.ids),flush=True)
            last = time.monotonic()
    if (sim.time!=wave.END or len(sim.ids)!=60 or checked!=61 or sim.host.divisions
            or len(sim.regulatory.events)!=30):
        raise ValueError('Live removal did not complete all thirty surviving divisions')
    force_record(sim)
    save_native(folder,sim)
    E.write_json(folder/'events.json',sim.regulatory.events)
    E.write_json(folder/'mechanical-events.json',sim.event_audits[31:])
    E.write_json(folder/'complete.json',dict(time=sim.time,cells=60,surviving_births=30))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--first',action='store_true')
    group.add_argument('--case',type=int,choices=range(len(pilot.CASES)))
    args = parser.parse_args()
    torch.set_num_threads(1)
    try:
        case = pilot.CASES[0 if args.first else args.case]
        run(case)
        from . import fresh_live_ablation_score as score
        score.evaluate(case)
        if args.first:
            h,cue,bit,arm = case
            checked = E.R.read(OUT/f'h{h}'/f'{cue}-l{bit}-{arm}'/'comparison.json')
            if not checked['chemistry_agreement']:
                raise ValueError('Initial live-removal result needs chemistry refinement')
            following = pilot.CASES[1]
            run(following)
            score.evaluate(following)
    except Exception:
        E.write_json(OUT/'pilot-failure.json',dict(traceback=traceback.format_exc()))
        raise


if __name__=='__main__':
    main()
