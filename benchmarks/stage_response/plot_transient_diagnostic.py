"""Saved full-fit trajectories: error windows, without interpolated events."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/transient-diagnostic-v1')

def main():
    r=json.loads((ROOT/'result.json').read_text());fig,axes=plt.subplots(2,2,figsize=(10,7),layout='constrained')
    for ax,row in zip(axes.flat,[t for t in r['timing'] if t['fit']=='full']):
        s=row['samples'];times=[x['time']/.1 for x in s]
        ax.plot(times,[x['fraction_score'] for x in s],'o-',color='#226b99',label='Fraction / treatment-effect error')
        ax.plot(times,[x['rank_score'] for x in s],'s-',color='#bd602a',label='Marker-correlation error')
        ax.axhline(1,color='#47684e',ls='--');ax.axhspan(0,1,color='#c6e7cf',alpha=.5)
        ax.set(title=row['experiment'],xlabel='Model time / G relaxation time',ylabel='Worst error / allowed error',ylim=(0,None))
    handles,labels=axes[0,0].get_legend_handles_labels()
    fig.legend(handles,labels,loc='outside lower center',ncol=2)
    fig.suptitle('Fraction and marker constraints do not overlap in the selected windows\nFull-fit saved samples; both curves must be ≤1 at the same time',fontsize=13)
    fig.savefig(ROOT/'timing_conflict.png',dpi=170);fig.savefig(ROOT/'timing_conflict.svg')

if __name__=='__main__':main()
