"""Plot nearness, absolute profile change, and actual versus perceived signal."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def load(root,key):
    with np.load(root/'cases'/f'{key}.npz',allow_pickle=False) as z:return {k:z[k] for k in z.files}


def plot(root):
    root=Path(root);cfg=json.loads((root/'registration.json').read_text())['protocol'];p=cfg['parameters'];n=cfg['cells']
    B=np.array([(p['vsg1']+p['vsg2'])/p['kdg'],(p['vsn1']+p['vsn2'])/p['kdn'],(p['vsfr1']+p['vsfr2'])/p['kdfr'],1.])
    v=cfg['primary_variant'];native=load(root,f'native-plus-{v}');ref=native['state'][:,:4*n].reshape(-1,n,4)
    fig,axes=plt.subplots(2,3,figsize=(15.3,8.5),layout='constrained')
    for row,arm in enumerate(['crossed_live','crossed_replay']):
        d=load(root,f'{arm}-plus-{v}');y=d['state'];t=d['times'];x=y[:,:4*n].reshape(-1,n,4);actual=y[:,4*n:5*n]/d['capacities']
        for site,color in zip(d['targets'],['#2267b3','#c06a20']):
            k=d['origin'][site];D=np.sqrt(np.mean(((x[:,site]-ref[:,k])/B)**2,axis=1));R=np.sqrt(np.mean(((x[:,site]-ref[:,site])/B)**2,axis=1))
            label=f'Daughter {k} to site {site}'
            axes[row,0].plot(t,R-D,color=color,lw=2,label=label)
            axes[row,1].plot(t,D,color=color,lw=2,label=label)
            axes[row,2].plot(t,actual[:,site],color=color,lw=2,label=label)
            axes[row,2].plot(t,d['perceived_signal'][:,site],':',color=color,lw=1.8)
        for a in axes[row]:
            a.axvspan(260,280,color='#85b89f',alpha=.15,zorder=-1);a.set(xlim=(190,280),xlabel='Time (model units; exchange at 190)');a.grid(alpha=.15)
        axes[row,0].axhline(.01,color='#555',ls='--',lw=.9)
        axes[row,0].axhline(-.01,color='#555',ls='--',lw=.9)
        axes[row,0].set(ylim=(-.03,.55),ylabel='Recipient distance minus donor distance')
        axes[row,1].set(ylim=(-.015,.4),ylabel='Distance from dynamic donor reference (RMS)')
        axes[row,2].set(ylabel='Ligand concentration / perceived signal')
        title='Live ligand feedback' if row==0 else 'Recipient-signal replay at target cells'
        axes[row,0].set_title(title+'\nPositive margin = donor-nearer',fontsize=10)
        axes[row,1].set_title('Donor-nearer does not mean unchanged',fontsize=11)
        axes[row,2].set_title('Actual pools and perceived inputs',fontsize=11)
    axes[0,0].legend(loc='lower right',fontsize=8)
    axes[0,2].legend(handles=[Line2D([0],[0],color='black',ls=s,label=l) for s,l in [('-','Actual ligand'),(':','Perceived signal')]],loc='lower right',fontsize=8)
    fig.suptitle('Daughter profiles remain donor-nearer while profiles and surroundings change\nOne reciprocal pair; full ligand pools; recipient-site exposure initially reinforces donor directions',fontsize=13)
    out=root/'figures';out.mkdir(exist_ok=False)
    fig.savefig(out/'graph-daughter-exchange.png',dpi=170);fig.savefig(out/'graph-daughter-exchange.svg');plt.close(fig)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);args=p.parse_args();plot(args.root)
