"""Plot matched volume trajectories on the e2 acquisition clock."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def plot(directory, destination):
    results = json.loads((directory/'results.json').read_text())
    times = np.array(results['times_min'][2:])
    values = np.array([rows[2:] for rows in results['observations_pL'].values()])
    primary = np.array(results['observations_pL']['1.8'][2:])
    fitted = json.loads((directory/'fit'/'results.json').read_text())
    fit = next(r for r in fitted['scenarios'] if r['n']==192 and r['method']=='BDF')
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.9), layout='constrained')
    for i, ax in enumerate(axes):
        ax.axvspan(5, 30, color='#f3efe6', zorder=-4)
        if i == 2:
            ax.axhline(0, color='#8e8e8e', lw=.8)
        for source, color, label in [('closed','#8a5039','Transfer only'),
                                     ('pre_event','#276489','Pre-event supply'),
                                     ('event_budget','#27826c','Supply from event budget')]:
            row = next(r for r in results['scenarios'] if r['wall']=='peel' and r['threshold']=='1.8'
                       and r['n']==192 and r['method']=='BDF' and r['stiffness_ratio']==1
                       and r['supply']==source)
            with np.load(directory/row['trace']) as trace:
                a, b = trace['donor_pL'], trace['neighbor_pL']
                ax.plot(5+trace['seconds'][::5]/60, (a,b,b-a)[i][::5], color=color, lw=1.7,
                        label=label)
        with np.load(directory/'fit'/fit['trace']) as trace:
            a, b = trace['donor_pL'], trace['neighbor_pL']
            ax.plot(5+trace['seconds'][::5]/60, (a,b,b-a)[i][::5], color='#78538b',
                    ls='--', lw=1.8, label='Event budget + fitted stiffness')
        if i < 2:
            central = primary[:, i]
            alt = values[:, :, i]
        else:
            central = primary[:, 1] - primary[:, 0]
            alt = values[:, :, 1] - values[:, :, 0]
        ax.errorbar(times, central, yerr=np.stack([central-alt.min(axis=0),alt.max(axis=0)-central]),
                    fmt='o', color='#222222', ms=4, capsize=3, label='Movie, threshold range')
        ax.set(title=['Pocket A','Pocket B','When B overtakes A'][i],
               xlabel='Movie time (min)', ylabel=['Volume (pL)','Volume (pL)','B minus A (pL)'][i])
        ax.spines[['top','right']].set_visible(False)
    fig.legend(*axes[0].get_legend_handles_labels(), loc='outside lower center', ncol=3, frameon=False)
    fig.savefig(destination, dpi=170)
    plt.close(fig)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('directory',type=Path)
    parser.add_argument('figure',type=Path)
    args=parser.parse_args()
    plot(args.directory,args.figure)
