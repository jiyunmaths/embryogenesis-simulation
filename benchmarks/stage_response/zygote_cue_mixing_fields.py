"""Save the axial material slices needed to mix a spatial zygote cue."""
import os
import numpy as np
import torch

from embryo.development_gpu import occupancy64
from embryo.entry_cue_gpu import EntryCueGpu, cleavage_frame
from embryo.model import Config
from . import entry_cue_part_b as B
from .entry_cue_zygote_projection import SECOND_GPU

OUTPUT = B.ROOT / 'benchmarks/zygote-cue-mixing-v1'
POSITIONS = ('pole_plus', 'pole_minus', 'plane_plus', 'plane_minus')


def capture(task, reg):
    folder = OUTPUT/task['name']
    folder.mkdir(parents=True, exist_ok=True)
    target = folder/'slices.npz'
    if target.exists():
        return
    dt = reg['clocks'][task['clock']]
    cfg = dict(reg['baseline_config'], dt=dt, steps=round(24/dt), save_every=round(.15/dt))
    sim = EntryCueGpu.start(Config(**cfg), reg['chemistry'], task['orientation'])
    def occupancy(index):
        return occupancy64(sim.phi[index].double()+sim.phase_carry[index]).cpu().numpy()
    mother = occupancy(0)
    indices = np.indices(mother.shape, sparse=True)
    factors = (1,0,0) if task['orientation']=='aligned' else (1,2,3)
    bins = np.broadcast_to(sum(k*i for k,i in zip(factors,indices)), mother.shape).ravel()
    def slices(field):
        return np.bincount(bins, weights=field.ravel())
    xyz = sim.xyz.cpu().numpy()
    frame = cleavage_frame(task['orientation'])
    fields = dict(initial=slices(mother), initial_N=float(sim.regulatory.amounts[2][0,0,0]))
    for name,direction in zip(POSITIONS,(frame[0],-frame[0],frame[1],-frame[1])):
        patch = np.exp(-sum((xyz[i]-.6*direction[i])**2 for i in range(3))/(2*.2**2))
        fields[name] = slices(mother*(patch-(mother*patch).sum()/mother.sum()))
    while len(sim.ids)==1:
        if sim.time>=4.:
            raise RuntimeError('Missing first division')
        sim.step()
        sim.audit()
    event = sim.event_audits[0]
    recorded = B.read(B.OUT/task['name']/'mechanical-events.json')[0]
    fields['time'] = event['time']
    fields['daughter_mean_N'] = float(sim.regulatory.amounts[2][0,0].mean())
    for j,cell in enumerate(event['children']):
        fields[f'daughter{j}'] = slices(occupancy(sim.ids.tolist().index(cell)))
    fraction = fields['daughter0'].sum()/(fields['daughter0']+fields['daughter1']).sum()
    if abs(fraction-recorded['actual_fraction'])>1e-6 or abs(sim.time-recorded['time'])>dt:
        raise RuntimeError('Measured cut differs from registered geometry')
    fields['registered_fraction'] = recorded['actual_fraction']
    fields['registered_time'] = recorded['time']
    tmp = target.with_suffix('.partial.npz')
    np.savez_compressed(tmp, **fields)
    tmp.replace(target)
    print(task['name'], 'saved daughter ownership', flush=True)


if __name__=='__main__':
    if os.environ.get('CUDA_VISIBLE_DEVICES')!=SECOND_GPU or not torch.cuda.is_available():
        raise RuntimeError('Use the separate first-cleavage GPU')
    reg = B.read(B.REG)
    if any(B.sha(B.REPO/path)!=digest for path,digest in reg['sources'].items()):
        raise RuntimeError('Part B source mismatch')
    for task in reg['tasks']:
        capture(task,reg)
