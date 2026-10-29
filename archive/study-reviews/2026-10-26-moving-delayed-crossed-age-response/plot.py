"""Plot registered response distances; signs are nested within histories."""
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-delayed-crossed-age-response')
OUT = Path(__file__).resolve().parent
rows = json.loads((ROOT/'responses.json').read_text())
colors = ['#176b91', '#c46821', '#7851a1']
fig, axes = plt.subplots(1, 2, figsize=(11.6, 5.0), layout='constrained')
for ax, env, title in zip(axes, [18, 78], [
        'Late states → early tissue', 'Early states → late tissue']):
    for history, color in zip([1101, 1102, 1103], colors):
        values = []
        for stage, frozen in [('immediate', False), ('delayed', True), ('delayed', False)]:
            subset = sorted((x for x in rows if x['history'] == history
                             and x['environment_age'] == env and x['stage'] == stage),
                            key=lambda x: x['sign'])
            values.append([x['full_frozen_reference']['distances']['radau'] if frozen
                           else x['distances']['refined'] for x in subset])
        values = np.array(values)
        shown = values if env == 18 else np.maximum(values, 1e-5)
        ax.plot(range(3), shown.mean(axis=1), color=color, lw=1.4, alpha=.7)
        for i in range(3):
            for sign_index, offset in enumerate([-.035, .035]):
                censored = env == 78 and values[i, sign_index] < 1e-5
                ax.scatter(i+offset, shown[i, sign_index], s=42, color=color,
                           marker='v' if censored else ('o' if sign_index == 0 else 's'),
                           edgecolor='white', linewidth=.5, zorder=4)
    ax.axhline(.01, color='#555555', ls='--', lw=1)
    ax.set_title(title, loc='left', fontsize=13, weight='bold')
    ax.set_xticks(range(3), ['Immediate\nmoving', 'After 24 units\nfrozen', 'After 24 units\nmoving'])
    ax.set_xlim(-.25, 2.25)
    ax.spines[['top', 'right']].set_visible(False)
    ax.grid(axis='y', alpha=.15)
    if env == 18:
        ax.set_ylim(0, .62)
        ax.text(.03, .93, 'Distinct in 3/3 histories at both times', transform=ax.transAxes,
                fontsize=10, color='#333333')
        ax.text(.03, .04, 'Registered effect threshold: 0.01', transform=ax.transAxes, fontsize=9)
    else:
        ax.set_yscale('log')
        ax.set_ylim(6e-6, .1)
        ax.axhspan(6e-6, .01, color='#f2f2f2', zorder=-1)
        ax.text(.03, .91, 'Unresolved in 3/3 histories at both times', transform=ax.transAxes,
                fontsize=10, color='#333333')
        ax.text(.03, .74, 'Effect threshold: 0.01', transform=ax.transAxes, fontsize=9)
        ax.text(.03, .09, '▼ Values below 10⁻⁵ shown at the reporting floor',
                transform=ax.transAxes, fontsize=9)
    ax.set_ylabel('Dose-normalized response difference, E (RMS)')
legend = [Line2D([], [], color=c, marker='o', label=f'History {h}')
          for h, c in zip([1101, 1102, 1103], colors)]
fig.legend(handles=legend, loc='outside lower center', ncol=3, frameon=False)
fig.suptitle('Response distinctions survive a moving wait in early tissue', fontsize=16, weight='bold')
for extension in ['png', 'pdf']:
    fig.savefig(OUT/f'moving-delayed-crossed-age-responses.{extension}', dpi=180)
plt.close(fig)
