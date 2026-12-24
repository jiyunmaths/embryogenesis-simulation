"""Show reliability across the ten independent groups and the pooled cohort."""
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response import progenitor_erk_replication as study


def main():
    report=json.loads((study.REVIEW/'summary.json').read_text())
    old=next(r for r in json.loads((study.sensor.REVIEW/'summary.json').read_text())
             if r['erk_cv']==.02 and r['assignment']=='matched')
    pooled=report['arms']['matched']
    group=report['blocks']
    y=np.arange(len(group))
    fig,axes=plt.subplots(1,3,figsize=(9.0,4.0),sharey=True,layout='constrained')
    metrics=(('sensitivity','sensitivity_ci','sensitivity_interval',80,'Switches detected (%)'),
             ('FPR','FPR_ci','FPR_interval',15,'False-positive rate (%)'),
             ('wave_error','wave_ci','wave_interval',2.5,'Early ligand error (%)'))
    for ax,(key,new_ci,old_ci,limit,title) in zip(axes,metrics):
        values=[100*r['primary'][key] for r in group]
        ax.scatter(values,y,s=24,color='#247880')
        for row,estimate,ci,color in [(10.6,old[key],old[old_ci],'#606974'),
                                      (12,pooled[key],pooled[new_ci],'#173b64')]:
            ax.hlines(row,100*ci[0],100*ci[1],color=color,lw=2)
            ax.scatter(100*estimate,row,marker='D',color=color,s=36,zorder=3)
        ax.axvline(limit,color='#8e4d28',ls=':',lw=1.5)
        ax.set_title(title,fontsize=11)
        ax.spines[['top','right']].set_visible(False)
        ax.grid(axis='y',lw=.4,alpha=.2)
    axes[0].set_yticks([*y,10.6,12],[f'{r["first"]}–{r["last"]}' for r in group]+['Original 36','New cohort'])
    axes[0].invert_yaxis()
    axes[0].set_ylabel('History IDs')
    fig.savefig(study.REVIEW/'replication_by_group.png',dpi=185)


if __name__=='__main__':
    main()
