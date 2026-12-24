"""Account for the first resolved marker/ligand gap in a native generation."""
import argparse
from pathlib import Path

import numpy as np

from . import entry_cue_part_b as B
from .entry_cue_native_check import epoch
from .entry_cue_zygote_projection import OUTPUT


def first_gap(folder, result, reg):
    crossing = result['conditions']['native']['first']['population']
    n = crossing['count']
    species = ('N','G','ligand').index(crossing['species'])
    with np.load(folder/'native-geometry.npz') as data:
        t,vol,graph = [data[f'{k}_{n-1}'] for k in ('times','volumes','graphs')]
    end = np.searchsorted(t, crossing['time'])
    if t[end]!=crossing['time']:
        raise ValueError('Missing native knot')
    task = B.read(folder/'progress.json')['task']
    step = round(t[0]/reg['clocks'][task['clock']])
    row = B.read(folder/'observations'/f'step-{step:06d}.json')
    if row['time']!=t[0] or len(row['ids'])!=n:
        raise ValueError('Missing post-birth observation')
    low,high = [row['addresses'].index(a) for a in crossing['pair']]
    params=np.array([reg['chemistry'][k] for k in ('eta','theta','alpha','K','tau_g','tau_f','length_squared')])
    y0=np.asarray(row['paths']['2']['amounts'])[0,:,:,None].copy()
    y,_=epoch(y0,t[:end+1],vol[:end+1],graph[:end+1],np.array(row['q']),
              np.array(row['u']),params,np.empty(0,dtype=np.int64))
    def gap(array):
        return float(np.log(array[high]/array[low]))
    a0, a1 = y0[species,:,0], y[species,:,0]
    initial = gap(a0/vol[0])
    amount = gap(a1)-gap(a0)
    dilution = gap(vol[0])-gap(vol[end])
    final = gap(a1/vol[end])
    np.testing.assert_allclose(initial+amount+dilution,final,atol=1e-13,rtol=0)
    if abs(crossing['log_range'][species]-final)>1e-7:
        raise ValueError('Independent wave restart failed to reproduce the first gap')
    return dict(addresses=crossing['pair'], species=crossing['species'], start=t[0],
                end=t[end], initial=initial, amount_change=amount, inverse_volume_change=dilution,
                final=final)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=OUTPUT)
    args=parser.parse_args()
    reg=B.read(B.REG)
    for f in sorted(args.output.glob('*/origin.json')):
        case=f.parent.name
        print(case,first_gap(B.OUT/case,B.read(f),reg))


if __name__=='__main__':
    main()
