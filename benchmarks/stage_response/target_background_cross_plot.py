"""Factorial classifications and resolved background effects from saved readouts."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def plot(root):
    root=Path(root);reg=json.loads((root/'registration.json').read_text());cfg=reg['protocol'];r=json.loads((root/'result.json').read_text());v=cfg['primary_variant'];ids=cfg['targets_plus']
    outcomes={o['arm']:o for o in r['outcomes'] if o['sign']=='plus' and o['variant']==v}
    arms=[['native_native','native_remodeled'],['switched_native','switched_remodeled']]
    fig,axs=plt.subplots(1,3,figsize=(12,4.5),gridspec_kw=dict(width_ratios=[1,1,1.2]))
    for ax,site,title in zip(axs[:2],ids,['Site 1 (originally G-rich)','Site 2 (originally N-rich)']):
        matrix=np.array([[next(c for c in outcomes[a]['cells'] if c['site']==site)['retention']['final_profile_margin'] for a in row] for row in arms])
        im=ax.imshow(matrix,cmap='RdBu_r',vmin=-.55,vmax=.55,aspect='equal')
        for i in range(2):
            for j in range(2):
                row=next(c for c in outcomes[arms[i][j]]['cells'] if c['site']==site);label='Original' if row['classification']=='original_profile' else 'Reversed' if row['classification']=='reversed_profile' else 'Mixed'
                ax.text(j,i,f'{label}\n{matrix[i,j]:+.3f}',ha='center',va='center',color='white',fontsize=12)
        ax.set_xticks([0,1],['Native','Remodeled']);ax.set_yticks([0,1],['Native','Switched']);ax.set_xlabel('Starting background');ax.set_ylabel('Target intracellular donor');ax.set_title(title,fontsize=11)
        ax.spines[['top','right','left','bottom']].set_visible(False)
    ax=axs[2];contrasts={o['name']:o for o in r['contrasts'] if o['sign']=='plus' and o['variant']==v}
    for index,(name,label) in enumerate([('background_with_native_target','Native target'),('background_with_switched_target','Switched target')]):
        for j,(site,color) in enumerate(zip(ids,['#6A3D9A','#008060'])):
            c=next(c for c in contrasts[name]['cells'] if c['site']==site);final=c['final_distance'];low=c['late_minimum_distance'];high=c['late_maximum_distance'];x=index+(-.12 if j==0 else .12)
            ax.errorbar(x,final,yerr=np.array([[max(0.,final-low)],[max(0.,high-final)]]),fmt='o',color=color,capsize=4,label=f'Site {site}' if index==0 else None)
            ax.annotate(f'{final:.1e}',(x,final),xytext=(-3,-14),textcoords='offset points',ha='center',fontsize=8)
    ax.set_yscale('log');ax.set_ylim(1e-10,.3);ax.set_xlim(-.5,1.5);ax.set_xticks([0,1],['Native target','Switched target']);ax.axhline(.01,color='black',ls='--',lw=1)
    ax.set_title('Effect of background at fixed target state',fontsize=10);ax.set_ylabel('Normalized GNRE RMS separation');ax.legend(fontsize=8,loc='lower left');ax.grid(axis='y',alpha=.2);ax.spines[['top','right']].set_visible(False)
    fig.suptitle('Target state determines the late profile class in both starting backgrounds',fontsize=13)
    fig.text(.30,.12,'Heatmaps: late class and final d(original) − d(opposite).\nPositive = opposite-nearer; negative = original-nearer.',ha='center',fontsize=8)
    fig.text(.82,.12,'Points: endpoint; whiskers: late range.\nDashed line: unchanged 0.01 effect threshold.',ha='center',fontsize=8)
    fig.text(.5,.025,'One engineered pair, natural full ligand dynamics; 280–370 follow-up, 350–370 assessment. No isolated-cell memory claim.',ha='center',fontsize=9)
    fig.subplots_adjust(left=.065,right=.985,top=.83,bottom=.30,wspace=.43)
    folder=root/'figures';folder.mkdir(exist_ok=True)
    for ext in ['png','pdf']:fig.savefig(folder/('target-background-cross.'+ext),dpi=170)
    plt.close(fig)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root',type=Path);plot(parser.parse_args().root)
