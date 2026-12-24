"""Compare same-state interventions with the rate ranges and receiver pressure."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np


def plot(directory, dest):
    data=json.loads((directory/'results.json').read_text())
    raw=np.array(list(data['observed_rates'].values()))[:,0,:]
    obs=np.array(data['observed_rates']['1.8'][0])
    colors={'released':'#a25537','restored_nominal':'#416f97','held_absolute':'#33785e'}
    names={'released':'Released','restored_nominal':'Original drive restored','held_absolute':'Donor held at 50 Pa'}
    fig,(rates,pressure)=plt.subplots(1,2,figsize=(10.2,4.1),layout='constrained')
    lo,hi=raw.min(axis=0),raw.max(axis=0)
    rates.add_patch(Rectangle(lo,*(hi-lo),color='#b7b1aa',alpha=.32))
    rates.scatter(*obs,c='black',marker='x',s=55,label='Movie and threshold range')
    ref=[r for r in data['rows'] if r['n']==192 and r['method']=='BDF']
    for drive,color in colors.items():
        rows=[next(r for r in ref if r['drive']==drive and r['supply']==s) for s in ('early','late')]
        points=np.array([r['rates'][0] for r in rows])
        rates.plot(*points.T,color=color,lw=1.8,label=names[drive])
        for p,filled in zip(points,(False,True)):
            rates.scatter(*p,facecolors=color if filled else 'white',edgecolors=color,s=48,zorder=4)
    rates.axvline(0,color='#888',lw=.8)
    rates.set(xlabel='A volume change (pL/min)',ylabel='B volume change (pL/min)',
              title='Average rates, +30 to +60 min')
    rates.legend(frameon=False,fontsize=8,loc='upper right')
    for supply,style in [('early','--'),('late','-')]:
        r=next(r for r in ref if r['drive']=='held_absolute' and r['supply']==supply)
        with np.load(directory/r['file']) as d:
            t=5+d['seconds']/60
            pressure.plot(t,d['outlet_Pa'],ls=style,color='#416f97',label='B, '+supply+' supply')
            if supply=='late':
                pressure.plot(t,d['inlet_Pa'],color='#33785e',lw=2,label='A, fixed-pressure arm')
    pressure.set(xlabel='Movie time (min)',ylabel='Boundary pressure (Pa)',
                 title='Pressure builds in the receiving pocket')
    pressure.legend(frameon=False,fontsize=8,loc='lower right')
    for ax in (rates,pressure): ax.spines[['top','right']].set_visible(False)
    fig.savefig(dest,dpi=170)
    plt.close(fig)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('directory',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    plot(args.directory,args.output)
