"""Plot measured peaks for granddaughter 1101010 on the two spatial grids."""
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def draw(fine, original, output):
    trace = json.loads((fine/'gate-trace.json').read_text())
    gate = json.loads((fine/'gate.json').read_text())
    dt = json.loads((fine/'transfer.json').read_text())['dt']
    coarse = json.loads((original/'result.json').read_text())
    steps, peaks = np.asarray(trace['peaks']).T
    time = steps * dt
    points = [(r['time'], c['peak']) for r in coarse['observations']
              for c in r['offending_cells'] if c['address']==gate['target']]
    ct, cp = np.asarray(points).T
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), layout='constrained')
    for ax in axes:
        ax.plot(time, peaks, color='#00776a', linewidth=2.4, label='144³, every step')
        ax.scatter(ct, cp, s=38, marker='s', color='#bb501b', zorder=3, label='120³, saved fields')
        ax.axhline(.5, linewidth=1.2, linestyle='--', color='#333333', label='Core cutoff')
        ax.set_xlabel('Simulation time')
        ax.spines[['right','top']].set_visible(False)
        ax.grid(axis='y', alpha=.15)
    axes[0].set_ylabel('Peak cell phase, φ')
    axes[0].set_title('From birth', loc='left')
    axes[0].legend(frameon=False, fontsize=9)
    axes[1].set_xlim(38.455, 38.555)
    axes[1].set_ylim(min(cp.min(),peaks[-1])-.002, max(.503,peaks[np.searchsorted(time,38.455)])+.002)
    axes[1].set_title('Final interval', loc='left')
    fig.suptitle('Granddaughter 1101010 on the moving tissue')
    fig.savefig(output, dpi=180)
    plt.close(fig)


if __name__ == '__main__':
    data = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
    draw(data/'zygote-granddaughter-grid144-v1', data/'zygote-granddaughter-v1/stop-diagnostic-v1',
         Path(__file__).with_suffix('.png'))
