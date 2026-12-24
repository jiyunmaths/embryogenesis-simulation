"""Measure inheritance of one passive localized excess from actual zygote/daughter fields."""
import argparse
import os
from pathlib import Path

import numpy as np
import torch

from embryo.development_gpu import occupancy64
from embryo.entry_cue_gpu import EntryCueGpu, cleavage_frame
from embryo.model import Config
from embryo.reporting import write_json
from . import entry_cue_part_b as B


OUTPUT = B.ROOT / 'benchmarks/entry-cue-origin-v1'
SECOND_GPU = 'GPU-58eb27b5-82c6-5b40-14bc-0c962bede594'


def inherited_fraction(initial, excess, daughter0, daughter1):
    """Excess and occupancy per axial slice, ordered from minus to plus pole."""
    arrays = [np.asarray(x, dtype=float) for x in (initial, excess, daughter0, daughter1)]
    initial, excess, daughter0, daughter1 = arrays
    if len({x.shape for x in arrays}) != 1 or any(np.min(x)<0 for x in (initial,daughter0,daughter1)):
        raise ValueError('Incompatible axial occupancy arrays')
    if not np.isclose(excess.sum(), 0., atol=1e-12*initial.sum(), rtol=0.):
        raise ValueError('Initial spatial cue must conserve N')
    keep = initial > 0
    initial_edges = np.r_[0., np.cumsum(initial[keep])]
    primitive = np.r_[0., np.cumsum(excess[keep])] / initial.sum()
    initial_edges /= initial_edges[-1]
    final = daughter0 + daughter1
    final_edges = np.r_[0., np.cumsum(final)]
    final_edges /= final_edges[-1]
    inherited = np.diff(np.interp(final_edges, initial_edges, primitive))
    ownership = np.divide(daughter0, final, out=np.zeros_like(final), where=final>0)
    return np.array([inherited @ ownership, inherited @ (1.-ownership)])


def capture(task, reg, folder):
    cfg = dict(reg['baseline_config'], dt=reg['clocks'][task['clock']])
    cfg.update(steps=round(24/cfg['dt']), save_every=round(.15/cfg['dt']))
    sim = EntryCueGpu.start(Config(**cfg), reg['chemistry'], task['orientation'])
    xyz = sim.xyz.cpu().numpy()
    mother = occupancy64(sim.phi[0].double()+sim.phase_carry[0]).cpu().numpy()
    amount = float(sim.regulatory.amounts[2][0,0,0])
    # Both registered normal directions have integer Cartesian components.
    factors = (1,0,0) if task['orientation']=='aligned' else (1,2,3)
    indices = np.indices(mother.shape, sparse=True)
    bins = np.broadcast_to(sum(k*i for k,i in zip(factors, indices)), mother.shape).ravel()
    def slices(field):
        return np.bincount(bins, weights=field.ravel())
    initial = slices(mother)
    frame = cleavage_frame(task['orientation'])
    patches = {}
    for label, direction in zip(('pole_plus','pole_minus','plane_plus','plane_minus'),
                                (frame[0],-frame[0],frame[1],-frame[1])):
        patch = np.exp(-sum((xyz[i]-.60*direction[i])**2 for i in range(3))/(2*.20**2))
        bias = patch - (mother*patch).sum()/mother.sum()
        if np.min(1.+.5*bias)<=0:
            raise ValueError('Nonpositive local initial N')
        patches[label] = slices(mother*bias)
    while len(sim.ids)==1:
        if sim.time>=4:
            raise RuntimeError('Missing first cleavage')
        sim.step()
        sim.audit()
    birth = sim.event_audits[0]
    actual = B.read(B.OUT/task['name']/'mechanical-events.json')[0]
    if (abs(birth['time']-actual['time'])>cfg['dt'] or
            abs(birth['actual_fraction']-actual['actual_fraction'])>1e-6):
        raise ValueError('Repeat first cleavage diverged from source')
    children = []
    for idx in birth['children']:
        i = sim.ids.tolist().index(idx)
        children.append(slices(occupancy64(sim.phi[i].double()+sim.phase_carry[i]).cpu().numpy()))
    share = children[0].sum()/sum(d.sum() for d in children)
    if abs(share-actual['actual_fraction'])>1e-6:
        raise ValueError('Daughter fields disagree with recorded fractions')
    birth_amount = sim.regulatory.amounts[2][0,0].cpu().numpy()
    records = {}
    for label, excess in patches.items():
        h = inherited_fraction(initial, excess, *children)
        for amplitude in (.05,.5):
            delta = amount * amplitude * h
            if abs(delta.sum())>amount*1e-12 or np.min(birth_amount+delta)<=0:
                raise ValueError('Invalid spatial inheritance')
            records[f'{label}_{amplitude}'] = dict(delta=delta.tolist(), signed_dose=delta[0]/birth_amount.mean())
    write_json(folder/'projection.json', dict(case=task['name'], time=birth['time'], recorded_time=actual['time'],
               fraction=share, recorded_fraction=actual['actual_fraction'], initial_N=amount,
               daughter_baseline_N=birth_amount.tolist(), arms=records))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUTPUT)
    args = parser.parse_args()
    if os.environ.get('CUDA_VISIBLE_DEVICES')!=SECOND_GPU or not torch.cuda.is_available():
        raise RuntimeError('Use the separate screen GPU for first-cleavage geometry')
    reg = B.read(B.REG)
    for task in reg['tasks']:
        folder = args.output/task['name']
        folder.mkdir(parents=True, exist_ok=True)
        capture(task, reg, folder)
        print(task['name'], 'captured', flush=True)


if __name__ == '__main__':
    main()
