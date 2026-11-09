"""Plot searched, independently audited forecast widths; not uncertainty CIs."""
from pathlib import Path
import hashlib,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE=Path(__file__).resolve().parent
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/shared-optics-identifiability-v1')

def main():
    result=json.loads((ROOT/'result.json').read_text());review=json.loads((ROOT/'review.json').read_text())
    assert review['status']=='pass' and review['result_sha256']==hashlib.sha256((ROOT/'result.json').read_bytes()).hexdigest()
    lookup={(r['n'],r['diversity'],r['schedule'],r['optics']):r for r in result['cases']}
    fig,axes=plt.subplots(2,2,figsize=(10.8,7),layout='constrained')
    order=[(4,'hourly_offset'),(8,'hourly_offset'),(4,'hourly_aligned'),(8,'hourly_aligned')]
    labels=['4 cells\n2 points','8 cells\n2 points','4 cells\n3 points','8 cells\n3 points'];x=np.arange(4)
    for col,diversity in enumerate(['heterogeneous','repeated']):
        for row,tube in enumerate(['exact','one_percent']):
            ax=axes[row,col]
            for shift,optics,color,label in [(-.18,'unshared','#c66a43','Cell-specific optics'),(.18,'shared','#237f87','Shared optics')]:
                values=[100*lookup[n,diversity,s,optics]['tubes'][tube]['first_four_forecast_separation'] for n,s in order]
                ax.bar(x+shift,values,width=.34,color=color,label=label,zorder=3)
            ax.axhline(1,color='.3',lw=.9,ls='--',label='1% ambiguity threshold');ax.set_xticks(x,labels)
            ax.set_ylabel('Found forecast spread (% of baseline)');ax.spines[['top','right']].set_visible(False)
            ax.grid(axis='y',alpha=.2,zorder=0)
            if row==0:ax.set_yscale('log');ax.set_ylim(.0001,100)
            else:ax.set_ylim(0,45)
            ax.set_title(('Diverse' if diversity=='heterogeneous' else 'Identical')+' trajectories — '+('near-exact prefit' if tube=='exact' else '1% prefit budget'))
    handles,legends=axes[0,0].get_legend_handles_labels();fig.legend(handles,legends,loc='outside lower center',ncol=3,frameon=False)
    fig.suptitle('Shared calibration pools information from different cell histories',fontsize=14)
    destination=HERE.parents[1]/'docs/figures';destination.mkdir(exist_ok=True)
    for suffix in ['png','pdf']:
        p=destination/f'shared_optics_identifiability_20261108.{suffix}';fig.savefig(p,dpi=180);print(p)
    plt.close(fig)

if __name__=='__main__':main()
