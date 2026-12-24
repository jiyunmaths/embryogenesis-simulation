"""Display embryo-level stack-Z differences and the sensitivity to the comparison group."""
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response.progenitor_erk_reversal_depth import REVIEW


def main():
    units = json.loads((REVIEW/'embryos.json').read_text())
    stats = json.loads((REVIEW/'summary.json').read_text())
    extra = json.loads((REVIEW/'audit_and_followup.json').read_text())['groups']
    fig, (ax,bx) = plt.subplots(1,2,figsize=(11,4.1), layout='constrained',
                                gridspec_kw={'width_ratios':[1,1.25], 'wspace':.12})
    for u in units:
        r = u['comparisons']['dz']
        if r['contrast'] is not None:
            ax.plot([0,1], [r['comparator_mean'],r['persistent_mean']], 'o-', color='#90a4ac', ms=4, lw=1)
    m = stats['primary_means']
    ax.plot([0,1],[m['comparator_mean'],m['persistent_mean']], 'D-',color='#1c5865',lw=2,label='Embryo mean')
    ax.axhline(0,color='#888',ls=':',zorder=0)
    ax.set(xticks=[0,1],xticklabels=['Reversal broke','Reversal persisted'],
           xlim=(-.16,1.16),ylabel='Mean z(GATA6+) − z(NANOG+) (µm)',title='Each line is one embryo')
    ax.legend(frameon=False,fontsize=9)
    items = [('Persistent − transient','primary','#1c5865'),
             ('Reversed − ordered at start','initial_reversal_vs_initially_ordered','#806241'),
             ('Always reversed − always ordered','persistent_vs_always_ordered','#806241')]
    for i,(_,k,color) in enumerate(items):
        r = extra[k]
        bx.plot(r['interval'],[i,i],color=color,lw=2)
        bx.scatter(r['contrast'],i,color=color,s=40)
    bx.axvline(0,color='#888',ls=':',zorder=0)
    bx.set(ylim=(2.5,-.5),yticks=range(3),yticklabels=[s for s,_,_ in items],
           xlabel='Difference in signed z-separation (µm)',title='Effect and 95% embryo interval')
    for a in (ax,bx):
        a.spines[['top','right']].set_visible(False)
    fig.savefig(REVIEW/'stack_position.png',dpi=170)
    plt.close(fig)


if __name__=='__main__':
    main()
