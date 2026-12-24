"""Plot the primary-profile trajectories in the completed 64-compartment control."""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def main():
    root = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/'
                'zygote-profile-persistence-v1/oblique_refined')
    with np.load(root/'frozen-series.npz') as parents, np.load(root/'graph-division-directional.npz') as children:
        times = parents['times']
        cut = np.flatnonzero(times == children['times'][0]).item()
        arm = parents['arms'].tolist().index(['plus','both_challenged'])
        sham = parents['arms'].tolist().index(['plus','sham'])
        maternal = parents['concentrations'][:, :cut]
        daughters = children['concentrations']
        origin = parents['origins'][arm]
        fig, axes = plt.subplots(1, 2, figsize=(9,3.8), sharex=True, sharey=True,
                                 layout='constrained')
        for ax, label, marker in zip(axes, (1,-1), ('N','G')):
            mask = origin == label
            ax.axvspan(24,27,color='#d9d9d9',alpha=.6)
            ax.axvline(times[cut],linestyle=':',lw=1.3,color='#363636')
            for species, color, symbol in ((0,'#16647b','N'),(1,'#9a492f','G')):
                for which, style in ((arm,'-'),(sham,'--')):
                    before = maternal[which, :, species][:, mask]
                    after = daughters[which, :, species][:, np.repeat(mask,2)]
                    center = np.r_[np.median(before,axis=1),np.median(after,axis=1)]
                    ax.plot(times,center,color=color,linestyle=style,lw=1.8 if which==arm else 1.,
                            label=symbol if which==arm else None)
                    if which == arm:
                        lower = np.r_[before.min(1),after.min(1)]
                        upper = np.r_[before.max(1),after.max(1)]
                        ax.fill_between(times,lower,upper,color=color,alpha=.18)
            ax.set_title(f'Initially {marker}-high',loc='left')
            ax.set_xlabel('Model time')
            ax.set_xlim(24,36)
            ax.set_xticks([24,27,30,33,36])
            ax.set_ylim(-.3,10.8)
            ax.spines[['right','top']].set_visible(False)
        axes[0].set_ylabel('Marker concentration')
        axes[0].legend(loc='center right',frameon=False)
        fig.savefig(Path(__file__).with_suffix('.png'),dpi=160)
        plt.close(fig)


if __name__=='__main__':
    main()
