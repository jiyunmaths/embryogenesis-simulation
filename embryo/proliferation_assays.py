"""Prespecified whole-generation schedule and formation readouts."""
import numpy as np
from .formation_division_assays import formation_overlap


def schedule(addresses, first=16.5, spacing=.1, seed=1203064):
    addresses=sorted(addresses)
    if addresses!=[format(i,'05b') for i in range(32)]:
        raise ValueError('All 32 starting lineages required')
    order=np.random.default_rng(seed).permutation(32)
    return {a:float(first+spacing*int(rank)) for a,rank in zip(addresses,order)}


def whole_generation_overlap(history,mechanical,origin=16.2):
    result=formation_overlap(history,mechanical,origin)
    new=[e for e in mechanical if e['time']>origin]
    result['new_parent_addresses']=[e['parent_address'] for e in new]
    result['final_cells']=len(history[-1]['ids'])
    result['whole_generation_completed']=bool(len(new)==32 and result['final_cells']==64
        and set(result['new_parent_addresses'])=={format(i,'05b') for i in range(32)})
    return result
