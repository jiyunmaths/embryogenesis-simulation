"""Show the measured ERK duration distributions and the matched forecast gains."""
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response.sustained_erk_gata6 import REVIEW


def main():
    cells = json.loads((REVIEW/'tracks.json').read_text())['included']
    summaries = json.loads((REVIEW/'summary.json').read_text())['endpoints']
    fig, (left,right) = plt.subplots(1,2,figsize=(10,3.5),layout='constrained')
    for label,name,color in [('EPI','NANOG only','#4c669d'),('DP','Both markers','#83708c'),
                             ('PrE','GATA6 only','#a4521a')]:
        d = np.sort([r['duration'] for r in cells if r['truth']==label])
        left.step(np.r_[0,d,60],np.r_[0,np.arange(1,len(d)+1)/len(d),1],where='post',
                  label=f'{name} ({len(d)})',color=color,lw=2)
    left.set(xlim=(-1,61),ylim=(-.02,1.02),xlabel='Minutes above the embryo median ERK reading',
             ylabel='Cumulative fraction of cells', title='First-hour ERK by endpoint staining')
    left.legend(loc='lower right',frameon=False,fontsize=9)
    labels = ['Any GATA6 vs NANOG only','GATA6 only vs all others','GATA6 only vs NANOG only']
    right.axvline(0,color='#9ca3af',lw=1)
    for j,d in enumerate(summaries.values()):
        result = d['contrasts']['early_to_duration']
        lo,hi = result['interval']
        right.hlines(j,lo,hi,lw=2,color='#326a70')
        right.plot(result['gain'],j,'o',color='#20545a')
    right.set(yticks=range(3),yticklabels=labels,ylim=(2.5,-.5),xlabel='Gain in held-out log loss (nats)',
              title='Improvement over a single early reading',xlim=(-.015,.092))
    right.set_xticks([0,.02,.04,.06,.08])
    for ax in (left,right):
        ax.spines[['right','top']].set_visible(False)
        ax.title.set_fontsize(11)
    fig.savefig(REVIEW/'duration_and_prediction.png',dpi=165)
    plt.close(fig)


if __name__=='__main__':
    main()
