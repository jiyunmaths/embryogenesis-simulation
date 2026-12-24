"""Plot the inherited challenge and common-state withdrawal fork from saved arrays."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def plot(root):
    root=Path(root);cfg=json.loads((root/'registration.json').read_text())['protocol'];n=cfg['cells'];v=cfg['primary_variant'];parent=Path(cfg['parent_root']);pv=cfg['parent_variant'][v];B=np.array([2.202,1.856,5.6,1.])
    def load(folder,key):
        with np.load(Path(folder)/'cases'/f'{key}.npz') as d:return {k:d[k] for k in d.files}
    prefix=load(parent,f'bounded_opposing-plus-{pv}');prefixref=load(parent,f'native-plus-{pv}');native=load(root,f'native-plus-{v}')
    def intracellular(d):return d['state'][:,:4*n].reshape(-1,n,4)
    xp=intracellular(prefix);rp=intracellular(prefixref);r=intracellular(native);ids=cfg['targets_plus']
    fig,axs=plt.subplots(2,3,figsize=(12,6.6),sharex=True)
    for row,(site,opp) in enumerate(zip(ids,ids[::-1])):
        tp=prefix['times'];tf=native['times'];tt=np.r_[tp,tf[1:]]
        for col in [0,1]:
            axs[row,col].plot(tt,np.r_[rp[:,site,col],r[1:,site,col]]/B[col],color='#777777',lw=1,label='Native original site')
            axs[row,col].plot(tt,np.r_[rp[:,opp,col],r[1:,opp,col]]/B[col],color='#009E73',ls='--',lw=1,label='Opposite native reference')
            axs[row,col].plot(tp,xp[:,site,col]/B[col],color='#CC79A7',lw=1.8,label='Common bounded challenge')
        D0=np.sqrt(np.mean(((xp[:,site]-rp[:,site])/B)**2,1));D1=np.sqrt(np.mean(((xp[:,site]-rp[:,opp])/B)**2,1))
        axs[row,2].plot(tp,D0-D1,color='#CC79A7',lw=1.8)
        for arm,color,label in [('maintained','#D55E00','Input maintained'),('withdrawn','#0072B2','Input withdrawn')]:
            d=load(root,f'{arm}-plus-{v}');x=intracellular(d)
            for col in [0,1]:axs[row,col].plot(tf,x[:,site,col]/B[col],color=color,lw=1.8,label=label)
            D0=np.sqrt(np.mean(((x[:,site]-r[:,site])/B)**2,1));D1=np.sqrt(np.mean(((x[:,site]-r[:,opp])/B)**2,1));axs[row,2].plot(tf,D0-D1,color=color,lw=1.8)
        axs[row,2].axhline(.01,color='black',ls=':',lw=1);axs[row,2].axhline(-.01,color='black',ls=':',lw=1)
        for ax in axs[row]:
            ax.axvline(280,color='black',ls='--',lw=1);ax.axvspan(350,370,color='#999999',alpha=.12);ax.grid(alpha=.15);ax.spines[['top','right']].set_visible(False)
        axs[row,0].set_ylabel(f'Site {site}: '+('originally G-rich' if rp[0,site,0]>rp[0,opp,0] else 'originally N-rich')+'\nNormalized activity')
    for ax,title in zip(axs[0],['G / G bound','N / N bound','Opposite-nearer profile margin']):ax.set_title(title,fontsize=11)
    for ax in axs[1]:ax.set_xlabel('Model time (arbitrary units)')
    axs[0,0].legend(fontsize=7,loc='upper right');axs[0,2].text(.03,.05,'Positive: nearer reversed reference\nNegative: nearer original reference',transform=axs[0,2].transAxes,fontsize=8,bbox=dict(facecolor='white',edgecolor='none',alpha=.9))
    fig.suptitle('Induced profiles persist after input withdrawal in the coupled network',fontsize=13)
    fig.text(.5,.018,'Withdrawal at 280; assessment 350–370. One fixed graph, full ligand dynamics; cell-autonomous memory is not established.',ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.045,1,.95));folder=root/'figures';folder.mkdir(exist_ok=True)
    for ext in ['png','pdf']:fig.savefig(folder/('opposing-input-withdrawal.'+ext),dpi=170)
    plt.close(fig)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root',type=Path);plot(parser.parse_args().root)
