"""Display the embryo-specific estimates alongside the spatial-label control."""
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response.sister_nanog_neighbor import REVIEW


def main():
    data = json.loads((REVIEW / 'summary.json').read_text())
    scrambled = np.load(REVIEW / 'shuffled_effects.npy')
    observed = data['analyses']['primary']['adjusted_near_minus_far']
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.3, 3.7), sharex=True,
                                      layout='constrained', gridspec_kw={'width_ratios': [1, 1.3]})
    color = '#005b72'
    movies = data['by_movie']
    entries = [(unit, values['adjusted_near_minus_far']) for unit, values in movies.items()]
    entries.append(('Embryos weighted equally', observed))
    left.axvline(0, color='#adb9bd', linewidth=1)
    for y, (name, value) in enumerate(entries):
        left.plot(value, y, marker='D' if y == 3 else 'o', color=color, markersize=7)
        left.annotate(f'{value:+.2f}', (value, y), xytext=(7, 0),
                      textcoords='offset points', va='center', fontsize=9)
    left.set_yticks(range(len(entries)), [name for name, _ in entries])
    left.set_ylim(3.6, -.6)
    left.set_title('Estimates from the three movies', loc='left', fontsize=12)
    right.hist(scrambled, bins=32, color='#c5d4db', edgecolor='white', linewidth=.45)
    right.axvline(scrambled.mean(), linestyle='--', linewidth=1.7, color='#3d4a55', label='Shuffle mean')
    right.axvline(observed, linewidth=2.5, color=color, label='Observed')
    right.set_ylabel('Random assignments')
    right.legend(frameon=False, loc='upper left', fontsize=9)
    right.set_title('Where the observed estimate falls', loc='left', fontsize=12)
    for ax in (left, right):
        ax.spines[['top', 'right', 'left']].set_visible(False)
        ax.tick_params(axis='y', length=0)
    fig.supxlabel('Adjusted GATA6 change, nearer minus farther sister (entry-frame GATA6 IQRs)', fontsize=10)
    fig.savefig(REVIEW / 'sister_neighbor_comparison.png', dpi=165)
    plt.close(fig)


if __name__ == '__main__':
    main()
