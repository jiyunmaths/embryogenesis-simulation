"""Plot independently checked, baseline-subtracted instantaneous responses."""
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

folder = Path(__file__).resolve().parent
review = json.loads((folder/'review.json').read_text())
fig, axes = plt.subplots(1, 3, figsize=(13.4, 4.7))
colors = ['#2563a6', '#c46716', '#248264']
labels = ['Tension\n'+r'$c_\gamma=0.9$', 'Adhesion\n'+r'$c_A=0.9$', 'Polarity\n'+r'$\chi=0.7$']
panels = [('moran_conductance', 'Contact-weight clustering', 'Excess rate of Moran\'s I'),
          ('axis_ratio', 'Tissue elongation', 'Excess rate of axis ratio'),
          ('segregation', 'Chemical-position separation', 'Excess rate of position moment')]
for ax, (key, title, ylabel) in zip(axes, panels):
    for j, (row, color) in enumerate(zip(review['fine_basis'], colors)):
        values = np.array([row['rates'][i][key] for i in (1, 2, 3)])*[.9, .9, .7]
        ax.scatter(np.arange(3)+(j-1)*.14, values, color=color, s=48,
                   label=f"History {row['history']}", zorder=3)
    ax.axhline(0, color='#333333', linewidth=.8)
    ax.set_xticks(range(3), labels)
    ax.set_title(title, fontsize=12)
    ax.set_ylabel(ylabel+' / model time')
    ax.grid(axis='y', alpha=.18)
    ax.spines[['top', 'right']].set_visible(False)
    ax.ticklabel_format(axis='y', style='sci', scilimits=(-2, 3), useMathText=True)
axes[0].legend(frameon=False, fontsize=9, loc='best')
fig.suptitle('Initial mechanical responses differ across clustering, shape and cell movement', fontsize=14, y=.98)
fig.text(.5, .90, 'Three mature feedback-off histories at t = 258; chemical values and polarity held fixed', ha='center', fontsize=10)
fig.text(.5, .025, 'Each coefficient varies alone. These are local derivatives, not evolved sorting or persistent shape changes.',
         ha='center', fontsize=10)
fig.tight_layout(rect=(0, .07, 1, .88), w_pad=2.0)
fig.savefig(folder/'mechanics-shape-screen.png', dpi=180)
fig.savefig(folder/'mechanics-shape-screen.pdf')
