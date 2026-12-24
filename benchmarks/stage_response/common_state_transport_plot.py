"""Plot common-state branches; overlay the prior local-start path as context."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def load(root,key):
    with np.load(root/'cases'/f'{key}.npz',allow_pickle=False) as z:return z['times'],z['state']


def plot(root):
    root=Path(root);cfg=json.loads((root/'registration.json').read_text())['protocol'];p=cfg['parameters'];n=cfg['cells']
    scale=np.array([(p['vsg1']+p['vsg2'])/p['kdg'],(p['vsn1']+p['vsn2'])/p['kdn']]);variant=cfg['primary_variant']
    fig,axes=plt.subplots(2,3,figsize=(15.5,8.8),layout='constrained')
    for row,context in enumerate(cfg['contexts']):
        t,y=load(root,f'{context}-plus-{variant}');x=y[:,:4*n].reshape(len(y),n,4)
        for gene,color in [(0,'#c06a20'),(1,'#2267b3')]:
            axes[row,0].plot(t,np.ptp(x[:,:,gene]/scale[gene],axis=1),color=color,lw=2)
            for i,ls in [(0,'-'),(1,'--')]:axes[row,1].plot(t,x[:,i,gene]/scale[gene],ls,color=color,lw=2)
        axes[row,0].axhline(.001,color='#555',ls=':',lw=1)
        F=y[:,4*n:5*n] if context=='local' else np.repeat(y[:,4*n:4*n+1],n,axis=1)
        for i,color in [(0,'#c06a20'),(1,'#2267b3')]:axes[row,2].plot(t,F[:,i],'-' if i==0 else '--',color=color,lw=2)
        if context=='local':
            oldt,old=load(Path(cfg['parent_root']),f'local-withdrawn_plus-{variant}-suffix')
            oldx=old[:,:4*n].reshape(len(old),n,4)
            for gene,ls in [(0,'-'),(1,'--')]:
                axes[row,0].plot(oldt,np.ptp(oldx[:,:,gene]/scale[gene],axis=1),ls,color='#9aa1a6',lw=1.3)
            axes[row,0].annotate('Prior local-cue start\n(different initial state)',xy=(29,.004),xytext=(42,.13),fontsize=8,color='#687278',arrowprops=dict(arrowstyle='-',color='#9aa1a6'))
        for ax in axes[row]:
            ax.axvspan(80,100,color='#85b89f',alpha=.12,zorder=-1);ax.set(xlim=(10,100),xlabel='Time (model units)');ax.grid(alpha=.15)
        axes[row,0].set(ylim=(-.02,1.02),ylabel='G/N range / invariant upper bound')
        axes[row,1].set(ylim=(-.02,1.02),ylabel='G/N activity / upper bound')
        axes[row,2].set(ylabel='Ligand F = perceived signal (equal reception)')
        label='Local exchange: 16-cell ring' if context=='local' else 'Shared dynamic pool: 16 cells'
        axes[row,0].set_title(label+' | contrast',fontsize=11)
        axes[row,1].set_title('Two cue-established cell groups',fontsize=11)
        axes[row,2].set_title('Uniform initial F; endogenous ligand retained',fontsize=10)
    axes[0,0].legend(handles=[Line2D([0],[0],color=c,label=l) for c,l in [('#c06a20','G'),('#2267b3','N'),('#9aa1a6','Prior local-cue start (G/N)')]],fontsize=8,loc='upper left')
    axes[0,1].legend(handles=[Line2D([0],[0],color=c,label=l) for c,l in [('#c06a20','G'),('#2267b3','N')]]+[Line2D([0],[0],color='black',ls=s,label=l) for s,l in [('-','Group with higher reception before 10'),('--','Group with lower reception before 10')]],fontsize=8,loc='upper left')
    axes[0,2].legend(handles=[Line2D([0],[0],color=c,ls=s,label=l) for c,s,l in [('#c06a20','-','Initially higher-reception group'),('#2267b3','--','Initially lower-reception group')]],fontsize=8,loc='lower right')
    fig.suptitle('Both transport models retain the same cue-established split\nIdentical G/N/R/E, uniform initial ligand, inherited budgets; no reception bias after time 10',fontsize=14)
    directory=root/'figures';directory.mkdir(exist_ok=False)
    fig.savefig(directory/'common-state-transport.png',dpi=170);fig.savefig(directory/'common-state-transport.svg');plt.close(fig)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root',type=Path);args=parser.parse_args();plot(args.root)
