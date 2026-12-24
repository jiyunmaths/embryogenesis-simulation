"""Show paired ligand exposure and tagged-cell responses during GATA6-high depletion."""
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response import progenitor_peer_ligand_replay as replay


def main():
    directory = Path(__file__).resolve().parent
    rows = json.loads((directory/'cells.json').read_text())
    delta, marker = [], {source: [] for source in replay.SOURCES}
    for row in rows:
        with np.load(replay.OUT/row['trace']) as data:
            t = data['times']
            baseline = data['native_G_ligand']
            delta.append(100*(data['remove_all_G_ligand']-baseline)/baseline)
            idx = list(data['G_ids']).index(row['focal'])
            for source in replay.SOURCES:
                marker[source].append(replay.classify(data[source+'_G_receiver'][:,idx]) == 'G')
    fig, (left,right) = plt.subplots(1,2,figsize=(10,3.8),layout='constrained')
    fig.suptitle('After depletion of two GATA6-high cells',fontsize=15,weight='bold')
    early = t <= 100
    left.plot(t[early],np.array(delta)[:,early].T,color='#89bcba',alpha=.48,lw=.95)
    left.plot(t[early],np.median(delta,axis=0)[early],color='#155c5a',lw=2.5,label='Median of 23 cells')
    left.set(xlabel='Model time',ylabel='Ligand increase after peer removal (%)',title='Ligand supplied to the tagged cell',xlim=(0,100))
    left.legend(frameon=False,loc='lower right')
    for source,color,label in [('native','#924d2e','Original ligand'),('remove_all','#155c5a','Peer-removal ligand')]:
        right.step(t,np.sum(marker[source],axis=0),where='post',lw=2,color=color,label=label)
    right.set_xscale('symlog',linthresh=10)
    right.set(xticks=[0,10,100,1000,2600],xticklabels=['0','10','100','1000','2600'],
              yticks=[0,5,10,15,20,23],ylim=(-1,24.5),xlim=(0,2900),
              xlabel='Model time (log scale after 10)',ylabel='Tagged cells that are GATA6-high',
              title='Response in the peer-removed tissue')
    right.legend(frameon=False,loc='center right')
    for ax in (left,right):
        ax.spines[['top','right']].set_visible(False)
        ax.grid(axis='y',alpha=.17)
    fig.savefig(directory/'peer_ligand_response.png',dpi=170)
    plt.close(fig)


if __name__=='__main__':
    main()
