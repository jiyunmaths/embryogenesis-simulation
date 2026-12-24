"""Show the two measured markers during recovery in the prespecified intermediate group."""
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response import progenitor_ligand_restoration as run


def main():
    folder = Path(__file__).resolve().parent
    rows = json.loads((folder/'cells.json').read_text())
    traces = {'restore':[], 'hold':[]}
    for row in rows:
        if row['cases']['d224_G_restore']['initial'] != 'O':
            continue
        with np.load(run.OUT/row['trace']) as saved:
            for action, group in traces.items():
                key = 'd224_G_'+action
                time = saved[key+'_time']
                group.append(saved[key+'_BDF'][time<=10,:2]/[2.202,1.856])
    time = time[time<=10]
    fig, axes = plt.subplots(1,2,figsize=(8.8,3.6),layout='constrained')
    for i,(ax,name,cutoff) in enumerate(zip(axes,('GATA6','NANOG'),(.8,.1))):
        for action,color,style,label in [('hold','#8A6044','--','Held at 87.5%'),
                                         ('restore','#126959','-','Restored to 100%')]:
            x = np.asarray(traces[action])[:,:,i]
            ax.fill_between(time,x.min(axis=0),x.max(axis=0),color=color,alpha=.12)
            ax.plot(time,np.median(x,axis=0),style,color=color,lw=2.2,label=label)
        ax.axhline(cutoff,ls=':',lw=1.3,color='#303030',label='Marker cutoff')
        ax.set(xlim=(0,10),xlabel='Time after restoration (model units)',ylabel='Normalized '+name)
        ax.spines[['top','right']].set_visible(False)
    axes[0].legend(frameon=False,fontsize=8,loc='lower right')
    fig.savefig(folder/'marker_recovery.png',dpi=160)
    plt.close(fig)


if __name__=='__main__':
    main()
