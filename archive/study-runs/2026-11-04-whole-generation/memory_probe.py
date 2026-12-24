"""Synthetic capacity test only; does not supply developmental evidence."""
import gc
import json
from pathlib import Path
import sys
import time

import numpy as np
import torch

HERE=Path(__file__).resolve().parent
REPO=HERE.parents[2]
sys.path.insert(0,str(REPO))
from embryo.model import Config
from embryo.attribute_development import AttributeSimulation
from embryo.proliferation_gpu import ProliferationGpu
from embryo.regulation import RegulatoryNetwork
from embryo.development_gpu import occupancy64


def main():
    torch.set_num_threads(1);start=time.monotonic()
    source=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/formation-during-division/sources/fine/final.npz')
    with np.load(source) as z:
        meta=json.loads(str(z['metadata']));chemistry=json.loads(str(z['reg_metadata']))['config']
        feedback=json.loads(str(z['feedback_spec']))
    config=Config(**dict(meta['config'],max_cells=64))
    host=AttributeSimulation(config,mode='no_feedback')
    host.time=16.2;host.step_number=round(host.time/config.dt)
    host.ids=np.arange(63);host.next_id=63;host.parents=np.arange(63)//2
    host.fate=np.zeros(63);host.due=np.full(63,np.inf)
    host.activator=np.full(63,1.03);host.inhibitor=np.full(63,.98)
    host.polarity=np.zeros((63,3));host.divisions={}
    host.lineage=[dict(id=i,parent=-1,birth=0.,division=None) for i in range(63)]
    axis=(np.arange(config.grid)+.5)*host.dx-config.extent
    xyz=np.array(np.meshgrid(axis,axis,axis,indexing='ij'))
    centers=np.array(np.meshgrid(*([np.linspace(-.9,.9,4)]*3),indexing='ij')).reshape(3,-1).T
    host.phi=np.array([1/(1+np.exp(np.sqrt(2)*(np.linalg.norm(xyz-c[:,None,None,None],axis=0)-.22)/config.interface_width))
                      for c in centers[:63]],dtype=np.float32)
    del xyz
    h=host.phi.astype(float);host.target=(h*h*(3-2*h)).sum((1,2,3))*host.dx**3
    host.initial_volume=float(host.target.sum());del h
    torch.cuda.empty_cache();torch.cuda.reset_peak_memory_stats()
    sim=ProliferationGpu(host,_restore=True)
    selected=[format(i,'05b') for i in range(32)]
    sim.addresses={i:format(i,'06b') for i in range(62)};sim.addresses[62]='11111'
    sim.post_spec=dict(condition='division',selected=selected,starting_addresses=selected,
        origin=16.2,source=str(source),source_sha256='synthetic-capacity-only',
        division_due={a:16.5+.1*i for i,a in enumerate(selected)})
    equilibrium=RegulatoryNetwork(np.eye(1),**{k:chemistry[k] for k in ('alpha','K','tau_g','tau_f')}).uniform()
    sim.attach_regulation(np.tile(equilibrium[:,None],(1,63))[None],chemistry)
    sim.attach_feedback(feedback);sim.fresh_spec=dict(seed=1203,synthetic_capacity=True)
    # Retain the same old force buffers that coexist with birth allocations
    # inside a coupled step, so this is not merely a steady-state tensor count.
    _,adhesion,_,_=sim.coefficients()
    retained=[sim.phi,sim.excluded,sim.gamma,sim.updated,sim.phase_carry,
              (adhesion@sim.shell2.flatten(1)).reshape(sim.phi.shape)]
    sim.divide(62)
    event=sim.host.divisions[62]
    fields=sim._cleavage(62,event)
    sim._complete_division(62,*fields)
    assert len(sim.ids)==64
    del retained,fields
    gc.collect();torch.cuda.empty_cache()
    for _ in range(8):sim.step()
    torch.cuda.synchronize()
    out=dict(synthetic=True,scientific_evidence=False,passed=True,grid=config.grid,
        completed_birth_from=63,completed_birth_to=len(sim.ids),post_birth_steps=8,
        allocated=torch.cuda.memory_allocated(),peak_allocated=torch.cuda.max_memory_allocated(),
        peak_reserved=torch.cuda.max_memory_reserved(),total_memory=torch.cuda.get_device_properties(0).total_memory,
        minimum_radius=float(((3*sim.geometry[:,0]/(4*np.pi))**(1/3)/sim.dx).min()),
        seconds=time.monotonic()-start)
    (HERE/'memory-probe.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)


if __name__=='__main__':main()
