"""Plot the two nominal NG-5 follow-up traces, with raw data in the calibrated units."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from benchmarks.stage_response import joint_marker_followup as study


def main():
    u = 'NG-5'
    data = study.read(study.REVIEW/'result.json')['followup'][u]
    records = data['nominal_traces']
    config = study.read(study.CONFIG)['recordings']
    anchors = np.array(study.read(study.previous.LAUNCH/'registration.json')['movie_anchors'])
    m = study.movie(config[u])
    # Reconstruct an unbroken chain from each final descendant back to its founder.
    parent = {k:i for i,kids in enumerate(m['children']) for k in kids}
    fig,axes=plt.subplots(len(records),1,sharex=True,sharey=True,figsize=(7.0,5.2),layout='constrained',squeeze=False)
    hours = np.arange(12,24)
    for ax,row in zip(axes[:,0],records,strict=True):
        i = m['index'][row['last_descendant']]
        times = {}
        while m['frame'][i] >= data['entry_frame'] + 12*4:
            elapsed = int(m['frame'][i])-data['entry_frame']
            if elapsed%4==0:
                times[elapsed//4] = m['xy'][i]
            i=parent[i]
        xy=study.scaled(np.stack([times[h] for h in hours]),anchors)
        assert all(study.profile(v)==row['calls'][str(h)] for h,v in zip(hours,xy))
        ax.axhspan(.4,.6,color='#c7cdd4',alpha=.3)
        ax.axvspan(13.95,16.05,color='#dbd2ba',alpha=.25)
        ax.axvline(16.5,color='#75808b',lw=.85,ls=':')
        for j,(name,color,mark) in enumerate([('NANOG','#195f8a','o'),('GATA6','#a74526','s')]):
            ax.plot(hours,xy[:,j],label=name,color=color,marker=mark,ms=4,lw=1.7)
        ax.set_title('Founder '+row['founder']+'   ·   hour-16 cell '+row['landmark_node'],loc='left',fontsize=10)
        ax.spines[['top','right']].set_visible(False)
    axes[0,0].legend(frameon=False,ncol=2,loc='upper left')
    axes[-1,0].set(xlabel='Hours after the 32-cell landmark',xticks=hours)
    fig.supylabel('Calibrated reporter level',fontsize=10)
    fig.suptitle('Two NG-5 lineages after a NANOG-high, GATA6-low call',fontsize=14)
    fig.savefig(study.REVIEW/'ng5_followup.png',dpi=170)
    plt.close(fig)


if __name__=='__main__':
    main()
