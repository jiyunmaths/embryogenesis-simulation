"""Plot matched held-out forecast gains and the persistence of ERK rank in each source."""
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response import sustained_erk_gata6 as movie
from benchmarks.stage_response.circuit_sustained_erk import REVIEW


def main():
    report = json.loads((REVIEW/'summary.json').read_text())
    sim_cells = [r for r in json.loads((REVIEW/'tracks.json').read_text()) if r['truth']!='unclassified']
    movie_cells = json.loads((movie.REVIEW/'tracks.json').read_text())['included']
    fig,(left,right) = plt.subplots(1,2,figsize=(10.2,3.5),layout='constrained',
                                   gridspec_kw={'width_ratios':[1.4,1]})
    outcomes = [('any_gata6','Any GATA6 vs NANOG only'), ('gata6_only','GATA6 only vs all others'),
                ('single_positive','GATA6 only vs NANOG only')]
    sources = [('Mouse movies',report['movies'],movie_cells,'#176e70',-.12),
               ('Fixed circuit',report['scenarios']['primary']['outcomes'],sim_cells,'#964615',.12)]
    left.axvline(0,color='#728291',lw=1)
    for source,summary,cells,color,offset in sources:
        for i,(name,_) in enumerate(outcomes):
            result = summary[name]['contrasts']['early_to_duration']
            lo,hi = result['interval']
            left.hlines(i+offset,lo,hi,color=color,lw=2)
            left.plot(result['gain'],i+offset,'o',color=color,label=source if i==0 else None)
        durations = np.array([r['duration'] for r in cells])
        location = np.arange(3)+offset*1.55
        right.bar(location,[np.mean(durations==0),np.mean((durations>0)&(durations<60)),np.mean(durations==60)],
                  width=.35,color=color,label=source)
    left.set(yticks=range(3),yticklabels=[s for _,s in outcomes],ylim=(2.6,-.7),
             xlabel='Gain over the early reading (nats per cell)',title='Does duration improve prediction?')
    right.set(xticks=range(3),xticklabels=['0','Between','60'],ylim=(0,.62),
              xlabel='First-hour minutes above median ERK',ylabel='Fraction of scored cells',
              title='How often does ERK cross the median?')
    right.legend(frameon=False,fontsize=8,loc='upper left',ncols=2)
    for ax in (left,right):
        ax.spines[['right','top']].set_visible(False)
        ax.title.set_fontsize(11)
    fig.savefig(REVIEW/'circuit_and_movie_duration.png',dpi=170)
    plt.close(fig)


if __name__=='__main__':
    main()
