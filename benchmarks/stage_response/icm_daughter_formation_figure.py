"""Draw the two experimental observations at their actual sampling units."""
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

from benchmarks.stage_response.icm_daughter_formation import REVIEW


def plot():
    result = json.loads((REVIEW/'result.json').read_text())
    families = json.loads((REVIEW/'families.json').read_text())['raw']
    colors = {'D':'#637fa1','N':'#0a7e68','G':'#ce691d','L':'#d2c8d6'}
    fixed = sorted(result['fixed_snapshots'].items(),key=lambda x:(x[1]['size'],x[0]))
    fig,(ax,bx)=plt.subplots(1,2,figsize=(9.2,4.25),gridspec_kw={'width_ratios':[1,1.4]})
    fig.subplots_adjust(left=.09,bottom=.24,right=.97,top=.8,wspace=.43)
    left=np.zeros(len(fixed))
    for label,s in [('DP','D'),('EPI','N'),('PRE','G'),('DN','L')]:
        values=[x['profiles'].get(label,0) for _,x in fixed]
        ax.barh(range(5),values,left=left,color=colors[s],height=.64)
        left+=values
    ax.set_yticks(range(len(fixed)),[f"{x['size']} cells" for _,x in fixed])
    ax.invert_yaxis()
    ax.set_xticks([0,4,8,12,16])
    ax.set_xlabel('ICM nuclei per fixed embryo')
    ax.set_title('Starting ICM composition',loc='left',fontsize=12)
    ax.spines[['top','right']].set_visible(False)
    rows,labels=[],[]
    for u,fs in families.items():
        for f in fs:
            labels.append(u+' · '+f['founder'].split('_')[1])
            rows.extend(d['hourly'] for d in f['daughters'])
    keys=' D N G L'.split()
    mat=np.zeros((len(rows),max(map(len,rows))),int)
    for i,r in enumerate(rows):
        mat[i,:len(r)]=[1+keys.index(code) for code in r]
    bx.imshow(mat,aspect='auto',interpolation='nearest',vmin=0,vmax=len(keys),
              cmap=ListedColormap(['white']+[colors[k] for k in keys]))
    bx.set_yticks(np.arange(len(labels))*2+.5, labels,fontsize=8)
    bx.set_xticks([0,2,4,6,8,10,12])
    for i in range(2,len(rows),2):
        bx.axhline(i-.5,color='white',lw=1.5)
    bx.set_title('Live daughters, grouped by mother',loc='left',fontsize=12)
    bx.set_xlabel('Hours from first postdivision reading')
    fig.legend(handles=[Patch(facecolor=colors[s],label=l) for s,l in
                        [('D','Double-positive'),('N','NANOG-only'),('G','GATA6-only'),('L','Double-low')]]
               +[Patch(facecolor='white',edgecolor='#b1b1b1',label='Movie ended')],ncol=5,loc='lower center',
               frameon=False,fontsize=9)
    fig.savefig(REVIEW/'icm_and_daughters.png',dpi=180)
    plt.close(fig)


if __name__=='__main__':
    plot()
