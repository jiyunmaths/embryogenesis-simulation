"""Small-device arithmetic check for tiled force and a conservative division control."""
import numpy as np
import torch
import json
from dataclasses import replace
from tempfile import TemporaryDirectory
from pathlib import Path

from embryo import proliferation_gpu as old
from embryo.development_gpu import ring_force
from embryo.reporting import write_json
from embryo.attribute_development import AttributeSimulation
from embryo.regulatory_torch import OnlineRegulatoryState
from .zygote_granddaughter_moving import active_force,quiet_force,Wave
from .zygote_granddaughter_assay import schedule
from .zygote_granddaughter_prepare import ROOT,M


@torch.inference_mode()
def birth_roundtrip():
    # A downsampled disposable fixture exercises only row allocation, an explicit
    # birth and restart. The premature split never enters a developmental score.
    src=M.ROOT/'oblique_fine'/'moving-latest.npz'
    host=AttributeSimulation.restore(src)
    host.phi=host.phi[:,::2,::2,::2].copy()
    host.config=replace(host.config,grid=60,max_cells=128)
    host.dx=2*host.config.extent/host.config.grid
    host.time=36.
    host.step_number=round(36/host.config.dt)
    sim=Wave(host,_restore=True)
    with np.load(src) as z:
        sim.addresses={int(i):a for i,a in json.loads(str(z['addresses'])).items()}
        sim.fresh_spec=json.loads(str(z['fresh_spec']))
        feedback=json.loads(str(z['feedback_spec']))
    due=schedule()
    sim.frame=M.cleavage_frame('oblique')
    sim.post_spec=dict(case='fixture',condition='division',origin=36.,selected=sorted(due),
                       starting_addresses=sorted(due),division_due=due)
    host.due[:]=[due[sim.addresses[int(i)]] for i in sim.ids]
    v,g=sim.regulatory_geometry()
    c=M.B.read(M.B.REG)['chemistry']
    sim.regulatory=OnlineRegulatoryState(36.,sim.ids.tolist(),v,g,v.new_ones((1,3,64)),c)
    sim.native_epochs=[[]]
    sim._record_native()
    sim.attach_feedback(feedback)
    sim.step()
    sim.divide(0)
    sim.step()
    event=sim.host.divisions[int(sim.ids[0])]
    sim._complete_division(0,*sim._cleavage(0,event))
    sim.step()
    with TemporaryDirectory() as t:
        path=Path(t)/'fixture.npz'
        sim.checkpoint(path)
        replica=Wave.load(path,'fixture')
        sim.step()
        replica.step()
        for k in ('phi','phase_carry','polarity','rounding','quality','chemical_correction'):
            if not torch.equal(getattr(sim,k),getattr(replica,k)):
                raise ValueError('Changed restarted field: '+k)
        if sim.addresses!=replica.addresses or len(sim.ids)!=65 or not torch.equal(sim.regulatory.amounts[2],replica.regulatory.amounts[2]):
            raise ValueError('Failed 65-cell restart')
    return dict(cells=len(sim.ids),identical_step_after_reload=True,scope='engineering fixture')


def run():
    device=torch.device('cuda:0')
    torch.manual_seed(1203128)
    rows=[]
    for count in (64,65,128):
        n=15
        x=torch.rand((count,n,n,n),device=device)*.7+.1
        scalar=torch.ones(count,dtype=torch.float64,device=device)
        data=[x,torch.rand_like(x),torch.rand_like(x,dtype=torch.float64),scalar.new_zeros((count,3)),
              scalar.new_zeros((count,3)),scalar,scalar*.01,torch.empty_like(x,dtype=torch.float64),
              torch.empty_like(x),torch.zeros(2,dtype=torch.int32,device=device),torch.zeros_like(x,dtype=torch.float64),
              torch.zeros(2,dtype=torch.int32,device=device)]
        events=scalar.new_zeros((count,7))
        events[::4]=scalar.new_tensor([1,1,0,0,0,.4,.8])
        for ring in (False,True):
            orig=[t.clone() for t in data]
            reference=[t.clone() for t in data]
            if ring:
                sc=(count,n,.04,2.24,.085,0.,3.,.0001171875,8.)
                ring_force(reference+[events],sc)
                active_force(orig+[events],sc)
            else:
                # Reference calls at most 64 cells, preserving its qualified kernel contract.
                sc=(count,n,1,.04,2.24,.085,0.,3.,.0001171875)
                quality=torch.zeros_like(reference[9])
                rounding=torch.zeros_like(quality)
                for group in np.array_split(np.arange(count),int(np.ceil(count/64))):
                    idx=slice(int(group[0]),int(group[-1])+1)
                    part=[t if j in (9,11) else t[idx] for j,t in enumerate(reference)]
                    old.spatial_force(part,(len(group),*sc[1:]))
                    quality+=reference[9];rounding+=reference[11]
                reference[9].copy_(quality);reference[11].copy_(rounding)
                quiet_force(orig,sc)
            for j in (8,9,10,11):
                if not torch.equal(orig[j],reference[j]):
                    raise ValueError(f'Tiled force disagreement for {count}, {ring}, buffer {j}')
            rows.append(dict(cells=count,active_ring=ring,equal_field_carry_and_counters=True))
    write_json(ROOT/'tiled-force-check.json',dict(passed=True,cases=rows,birth_roundtrip=birth_roundtrip()))


if __name__=='__main__':
    run()
