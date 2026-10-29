"""Plot audited delayed responses; sub-resolution values are visibly censored."""
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
review = json.loads((HERE / 'review.json').read_text())
assert review['passed']
effects = [
    'state_separation_env18_state18',
    'state_separation_env18_state78',
    'state_separation_env78_state18',
    'state_separation_env78_state78',
]
labels = ['18 → 18', '78 → 18', '18 → 78', '78 → 78']
colors = {-1: '#2467A6', 1: '#B45127'}
floor = 1e-5  # Display limit, distinct from the registered 0.01 effect threshold.
plt.rcParams.update({'font.size': 11, 'svg.fonttype': 'none'})
fig, axes = plt.subplots(1, 3, figsize=(14.4, 5.6), sharey=True)
fig.subplots_adjust(left=.075, right=.985, bottom=.29, top=.79, wspace=.09)
for ax, history in zip(axes, [1101, 1102, 1103]):
    for x, effect in enumerate(effects):
        for sign in [-1, 1]:
            r = next(r for r in review['comparisons']
                     if (r['history'], r['effect'], r['sign']) == (history, effect, sign))
            xs = [x - .17 + .055*sign, x + .17 + .055*sign]
            vals = [r['immediate_distances']['dop'], r['distances']['dop']]
            ax.plot(xs, [max(floor, v) for v in vals], color=colors[sign], lw=.8, alpha=.55)
            for delayed, (xx, v) in enumerate(zip(xs, vals)):
                ax.plot(xx, max(floor, v), marker='v' if v < floor else 'o',
                        ms=6.5, color=colors[sign], markeredgewidth=1.3,
                        markerfacecolor=colors[sign] if delayed else 'white')
    ax.set_yscale('log')
    ax.set_ylim(5e-6, 1)
    ax.set_xlim(-.5, 3.5)
    ax.axhline(.01, color='#555555', ls='--', lw=1)
    ax.set_xticks(range(4), labels)
    ax.set_title(f'History {history}', fontsize=13, pad=12)
    ax.set_xlabel('Donor-state age → recipient age', labelpad=10)
    ax.grid(axis='y', alpha=.16)
    ax.spines[['top', 'right']].set_visible(False)
axes[0].set_ylabel('Difference between low/high pulse responses\n(normalized waveform RMS)', labelpad=8)
fig.suptitle('Late-state response differences survive a 24-unit wait', fontsize=18, y=.97)
fig.text(.5, .895, 'Frozen contact geometry • all 16 chemical states evolve • six-unit challenges at matched doses',
         ha='center', fontsize=11.5)
handles = [
    Line2D([], [], marker='o', color='#555555', markerfacecolor='white', ls='', label='Immediate'),
    Line2D([], [], marker='o', color='#555555', ls='', label='After 24-unit wait'),
    Line2D([], [], color=colors[-1], label='Negative pulse'),
    Line2D([], [], color=colors[1], label='Positive pulse'),
    Line2D([], [], color='#555555', ls='--', label='Effect threshold: 0.01'),
]
fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(.5, .11), ncol=5, frameon=False)
fig.text(.5, .04, 'Downward triangles: computed differences below 10⁻⁵ (unresolved); plotted at the display limit.\n'
         'Three existing histories, selected high recipient. These are tissue-supported responses, not autonomous cell identities.',
         ha='center', va='center', fontsize=10, color='#444444')
for ext in ['png', 'svg']:
    fig.savefig(HERE / f'delayed-crossed-age-responses.{ext}', dpi=180, facecolor='white')
