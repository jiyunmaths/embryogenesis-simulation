"""Plot the registered joint-error series and history-level bootstrap intervals."""
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response import progenitor_snapshot_noise as study


def main():
    results=json.loads((study.REVIEW/'summary.json').read_text())
    joint=[r for r in results if r['source']=='joint']
    x=np.arange(len(joint))
    fig,axes=plt.subplots(1,3,figsize=(10.2,3.25),layout='constrained')
    panels=(('sensitivity','Switches detected (%)',80,'#006d77'),
            ('FPR','False-positive rate (%)',15,'#aa4b26'),
            ('early','Early ligand error (%)',2.5,'#38538c'))
    for ax,(key,title,limit,color) in zip(axes,panels):
        point=100*np.array([r[key] for r in joint])
        ci=100*np.array([r[key+'_interval'] for r in joint])
        ax.fill_between(x,ci[:,0],ci[:,1],color=color,alpha=.17)
        ax.plot(x,point,'o-',color=color,lw=1.7,ms=4)
        ax.axhline(limit,color='#606060',ls='--',lw=1.1)
        ax.set_title(title)
        ax.set_xticks(x,[f'{100*r["cv"]:g}' for r in joint],rotation=45,ha='right')
        ax.set_xlabel('Measurement CV (%)')
        if key=='sensitivity':
            ax.set_ylim(0,104)
        else:
            ax.set_ylim(bottom=0)
        ax.spines[['top','right']].set_visible(False)
    fig.savefig(study.REVIEW/'measurement_error.png',dpi=185)


if __name__=='__main__':
    main()
