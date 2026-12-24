"""Cell and signal accuracy as the ERK activity observation becomes noisier."""
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response import progenitor_erk_reading as study


def main():
    rows=json.loads((study.REVIEW/'summary.json').read_text())
    matched=[r for r in rows if r['assignment']=='matched']
    shuffled=next(r for r in rows if r['assignment']=='shuffled')
    x=np.arange(len(matched))
    pos=next(i for i,r in enumerate(matched) if r['erk_cv']==shuffled['erk_cv'])
    fig,axes=plt.subplots(1,3,figsize=(9.7,3.2),layout='constrained')
    for ax,(name,ci,title,limit) in zip(axes,[
        ('sensitivity','sensitivity_interval','Switches detected (%)',80),
        ('FPR','FPR_interval','False-positive rate (%)',15),
        ('wave_error','wave_interval','Early ligand error (%)',2.5)]):
        y=100*np.array([r[name] for r in matched])
        bounds=100*np.array([r[ci] for r in matched])
        ax.fill_between(x,bounds[:,0],bounds[:,1],color='#177984',alpha=.15)
        ax.plot(x,y,'o-',color='#177984',ms=4,lw=1.8,label='Cell-matched reading')
        ax.scatter([pos],[100*shuffled[name]],marker='D',s=30,color='#b75c28',zorder=3,label='Shuffled within class')
        ax.axhline(limit,color='#666666',linestyle=':',linewidth=1.1,label='Acceptance limit')
        ax.set(title=title,xlabel='ERK measurement CV (%)')
        ax.set_xticks(x,[f'{100*r["erk_cv"]:g}' for r in matched])
        ax.set_ylim(bottom=0)
        if name=='sensitivity':
            ax.set_ylim(0,104)
        ax.spines[['right','top']].set_visible(False)
    axes[0].legend(fontsize=7,loc='center left',bbox_to_anchor=(.01,.36),frameon=False)
    fig.savefig(study.REVIEW/'erk_precision.png',dpi=185)


if __name__=='__main__':
    main()
