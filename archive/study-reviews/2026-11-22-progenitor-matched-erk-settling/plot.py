"""Plot the only post-600 marker switch and its population share."""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response import progenitor_matched_erk_settling as study


def main():
    group = ('original', 1, 8)
    out = study.SOURCE.parent/study.STUDY
    with np.load(study.parent.path_for(study.SOURCE, *group, 'BDF')) as f:
        initial = study.audit.classify(f['original'][:64].reshape(16, 4))
        ids = f['variable_G_indices']
    panels = {}
    for arm, n in [('variable_G', len(ids)), ('variable_sham', len(initial))]:
        times, states = [], []
        for block in (800, 1000, 1200):
            with np.load(study.filename(out, block, (*group, arm))) as f:
                start = int(bool(times))
                times.append(f['times'][start:])
                states.append(f['BDF'][start:, :4*n].reshape(-1, n, 4))
        panels[arm] = np.concatenate(states)
    t = np.concatenate(times)
    fig, (cell, share) = plt.subplots(1, 2, figsize=(9.6, 3.6), layout='constrained')
    single = panels['variable_G'][:, np.flatnonzero(ids == 4)[0]]
    cell.plot(t, single[:, 0]/2.202, label='GATA6', color='#007b72', linewidth=2.6)
    cell.plot(t, single[:, 1]/1.856, label='NANOG', color='#80519a', linewidth=2.6)
    cell.set(title='One tracked double-positive cell', ylabel='Fraction of marker scale', ylim=(-.03, 1))
    share.axhline(100*float(study.audit.n_share(initial)), linestyle=':', linewidth=2,
                  color='#80519a', label='Original share')
    for arm, legend, color, style in [('variable_G', 'After GATA6-high depletion', '#007b72', '-'),
                                       ('variable_sham', 'Intact sham', '#53616b', '--')]:
        labels = study.audit.classify(panels[arm])
        shares = [100*float(study.audit.n_share(row)) for row in labels]
        share.step(t, shares, where='post', color=color, linestyle=style, linewidth=2.4, label=legend)
    share.set(title='The population containing that cell', ylabel='NANOG-high share of single-high cells (%)',
              ylim=(52, 60))
    for ax in (cell, share):
        ax.set_xlim(600, 1200)
        ax.set_xlabel('Model time since depletion')
        ax.legend(frameon=False, loc='best', fontsize=9)
        ax.spines[['right', 'top']].set_visible(False)
    fig.savefig(Path(__file__).with_name('delayed_replenishment.png'), dpi=170, facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    main()
