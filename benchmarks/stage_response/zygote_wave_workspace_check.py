"""Bitwise checks for the small-workspace continuation, including cleavage."""
import argparse
from dataclasses import replace
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import torch

from embryo.attribute_development import AttributeSimulation
from embryo.regulatory_torch import OnlineRegulatoryState
from embryo.reporting import write_json
from . import zygote_wave_workspace as C
from .zygote_granddaughter_width import FOLDER, WIDTH

W = C.W


def compare(reference, candidate):
    for name in ('phi','phase_carry','geometry','h','shell','occupied','activator','inhibitor',
                 'chemical_correction','polarity','target','quality','rounding'):
        if not torch.equal(getattr(reference,name),getattr(candidate,name)):
            raise ValueError('Memory-bounded workspace differs in '+name)
    for a,b in zip(reference.matrices(),candidate.matrices(),strict=True):
        if not torch.equal(a,b):
            raise ValueError('Transport matrix mismatch')
    if reference.addresses != candidate.addresses or reference.event_audits != candidate.event_audits:
        raise ValueError('Lineage or abscission audit mismatch')
    for parts in (1,2):
        for name in ('amounts','corrections','budgets'):
            if not torch.equal(getattr(reference.regulatory,name)[parts],getattr(candidate.regulatory,name)[parts]):
                raise ValueError('Regulatory mismatch in '+name)


@torch.inference_mode()
def run(candidate=C.CompactWave, report='workspace-check.json'):
    src = W.M.ROOT/'oblique_fine'/'moving-latest.npz'
    host = AttributeSimulation.restore(src)
    host.phi = host.phi[:,::2,::2,::2].copy()
    host.config = replace(host.config,grid=60,max_cells=128,interface_width=WIDTH)
    host.dx = 2*host.config.extent/60
    host.time = 36.
    host.step_number = round(36/host.config.dt)
    sim = W.Wave(host,_restore=True)
    with np.load(src) as z:
        sim.addresses = {int(i):a for i,a in json.loads(str(z['addresses'])).items()}
        sim.fresh_spec = json.loads(str(z['fresh_spec']))
        feedback = json.loads(str(z['feedback_spec']))
    sim.frame = W.M.cleavage_frame('oblique')
    due = W.schedule()
    sim.post_spec = dict(case='workspace-fixture',condition='division',origin=36.,selected=sorted(due),
                         starting_addresses=sorted(due),division_due=due)
    host.due[:] = [due[sim.addresses[int(i)]] for i in sim.ids]
    v,g = sim.regulatory_geometry()
    sim.regulatory = OnlineRegulatoryState(36.,sim.ids.tolist(),v,g,v.new_ones((1,3,64)),W.M.B.read(W.M.B.REG)['chemistry'])
    sim.native_epochs = [[]]
    sim._record_native()
    sim.attach_feedback(feedback)
    with TemporaryDirectory() as tmp:
        path=Path(tmp)/'fixture.npz'
        sim.checkpoint(path)
        compact = candidate.load(path,'workspace-fixture')
        compare(sim,compact)
        for action in ('quiet','ring','birth','after_birth'):
            for state in (sim,compact):
                if action=='ring':
                    state.divide(0)
                if action=='birth':
                    event=state.host.divisions[int(state.ids[0])]
                    state._complete_division(0,*state._cleavage(0,event))
                state.step()
            compare(sim,compact)
        compact.checkpoint(path)
        restored=candidate.load(path,'workspace-fixture')
        sim.step()
        restored.step()
        compare(sim,restored)
        del restored
    for count in (72,96,128):
        n=16
        torch.manual_seed(count)
        sim.phi=torch.rand((count,n,n,n),device=sim.device)
        compact.phi=sim.phi.clone()
        for s in (sim,compact):
            s.config=replace(s.config,grid=n)
            s.dx=2*s.config.extent/n
            s.ids=np.arange(count)
            s._allocate()
            s.refresh()
        for name in ('h','shell','occupied','geometry'):
            torch.testing.assert_close(getattr(sim,name),getattr(compact,name),atol=0,rtol=0)
        response=torch.linspace(-1,1,count,device=sim.device,dtype=torch.float64)
        ref=W.M.speed.rank2_adhesion(sim.shell2,response,sim.config.adhesion,0.)
        for lo in range(0,count,C.TILE):
            sl=slice(lo,lo+C.TILE)
            part=compact.phi[sl]
            ex=torch.empty_like(part)
            att=torch.empty_like(part,dtype=torch.float64)
            C.invoke(C.library().workspace_expand,(part,compact.excluded,compact.shell2,ex,att),
                     (n**3,len(part),sim.config.adhesion))
            if not torch.equal(att,ref[sl]) or not torch.equal(ex,sim.excluded[sl]):
                raise ValueError('Expanded force inputs differ at cell count '+str(count))
    write_json(FOLDER/report,dict(passed=True,fixture_counts=[64,65,72,96,128],
               grid=60,phase_carry_and_regulatory_state_exact=True,division_roundtrip=True,
               device=torch.cuda.get_device_name(),source_sha256={p.name:W.M.B.sha(p) for p in
               (Path(C.__file__),Path(C.__file__).with_suffix('.cu'),Path(__file__))}))


def native_interval():
    # A full-resolution equality check on a live narrow-width checkpoint.
    # Use the saved time, so the audit remains reproducible at any later restart.
    from .zygote_granddaughter_width import archived_arrays
    from time import monotonic, sleep
    source = FOLDER/'latest.npz'
    digest = W.M.B.sha(source)
    sim = C.CompactWave.load(source,'oblique_fine')
    if sim.config.grid!=144 or sim.config.interface_width!=WIDTH:
        raise ValueError('Wrong width/mesh for native interval comparison')
    out = FOLDER/'workspace-native-check'
    out.mkdir(exist_ok=True)
    start = sim.time
    steps = round(.075/sim.config.dt)
    tick = monotonic()
    for _ in range(steps):
        sim.step()
    seconds = monotonic()-tick
    i=round((sim.time-36)/.075)
    W.sample(sim,out,i)
    name=f'sample-{i:03}.npz'
    ref=FOLDER/'geometry'/name
    for _ in range(120):
        if ref.exists():
            break
        sleep(2)
    same=archived_arrays(ref)==archived_arrays(out/name)
    write_json(out/'comparison.json',dict(start=start,end=sim.time,steps=steps,cells=len(sim.ids),
               grid=sim.config.grid,width=WIDTH,same_arrays=same,wall_seconds=seconds,
               checkpoint_sha256=digest,workspace_sha256=W.M.B.sha(Path(C.__file__))))
    if not same:
        raise ValueError('Real 144-cubed sample differed from the dense reference')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--native',action='store_true')
    if parser.parse_args().native:
        native_interval()
    else:
        run()
