"""Plot the registered primary positive-cue paths; opposite sign is a rotation."""
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def load(root,context,arm,variant):
    name='zero' if arm=='no_cue' else 'plus'
    with np.load(root/'cases'/f'{context}-{name}-{variant}-prefix.npz') as z:
        t,y=z['times'],z['state']
    with np.load(root/'cases'/f'{context}-{arm}-{variant}-suffix.npz') as z:
        return np.r_[t,z['times'][1:]],np.r_[y,z['state'][1:]]


def plot(root):
    root=Path(root);cfg=json.loads((root/'registration.json').read_text())['protocol']
    n=cfg['cells'];p=cfg['parameters'];scales=np.array([(p['vsg1']+p['vsg2'])/p['kdg'],(p['vsn1']+p['vsn2'])/p['kdn']])
    fig,axes=plt.subplots(2,3,figsize=(15.5,8.8),layout='constrained')
    colors={'no_cue':'#7c8389','withdrawn_plus':'#007c91','maintained_plus':'#9850a2'}
    for row,context in enumerate(cfg['contexts']):
        for arm in ['no_cue','withdrawn_plus','maintained_plus']:
            t,y=load(root,context,arm,cfg['primary_variant']);x=y[:,:4*n].reshape(len(y),n,4)
            ranges=np.ptp(x[:,:,:2]/scales,axis=1)
            for gene,style in enumerate(['-',':']):
                axes[row,0].plot(t,ranges[:,gene],style,color=colors[arm],lw=2)
        axes[row,0].axhline(.001,color='black',lw=.8,ls='--')
        axes[row,0].set(ylabel='G/N range / invariant upper bound',ylim=(-.02,1.04))
        t,y=load(root,context,'withdrawn_plus',cfg['primary_variant']);x=y[:,:4*n].reshape(len(y),n,4)
        for gene,color in [(0,'#c06a20'),(1,'#2267b3')]:
            for i,style in [(0,'-'),(1,'--')]:
                axes[row,1].plot(t,x[:,i,gene]/scales[gene],style,color=color,lw=2)
        axes[row,1].set(ylabel='Withdrawn-arm G/N / upper bound',ylim=(-.02,1.04))
        F=y[:,4*n:5*n] if context=='local' else np.repeat(y[:,4*n:4*n+1],n,axis=1)
        weights=1+np.where(t<cfg['cue']['end'],cfg['cue']['amplitude'],0.)[:,None]*((-1.)**np.arange(n))[None,:]
        S=F*weights
        for i,color in [(0,'#c06a20'),(1,'#2267b3')]:
            axes[row,2].plot(t,F[:,i],'-',color=color,lw=2)
            axes[row,2].plot(t,S[:,i],':',color=color,lw=1.3)
        axes[row,2].set(ylabel='Withdrawn-arm ligand / perceived signal')
        for ax in axes[row]:
            ax.axvspan(0,10,color='#eac566',alpha=.23,zorder=-2)
            ax.axvspan(80,100,color='#99bcaa',alpha=.10,zorder=-2)
            ax.axvline(10,color='#987940',lw=.8,ls='--')
            ax.set(xlim=(0,100),xlabel='Time (model units)');ax.grid(alpha=.16)
        label='Local ligand: 16-cell ring' if context=='local' else 'Shared ligand: 16 cells'
        axes[row,0].set_title(label+' | contrasts',fontsize=11)
        axes[row,1].set_title('Temporary cue: regulatory profiles',fontsize=11)
        axes[row,2].set_title('Equal reception after time 10',fontsize=11)
    axes[0,0].legend(handles=[Line2D([0],[0],color=c,lw=2,label=l) for c,l in [('#7c8389','No cue'),('#007c91','Cue ends at 10'),('#9850a2','Cue maintained')]]+[Line2D([0],[0],color='black',ls=s,label=l) for s,l in [('-','G'),(':','N')]],fontsize=8,loc='lower right')
    axes[0,1].legend(handles=[Line2D([0],[0],color=c,label=l) for c,l in [('#c06a20','G'),('#2267b3','N')]]+[Line2D([0],[0],color='black',ls=s,label=l) for s,l in [('-','Initially higher reception'),('--','Initially lower reception')]],fontsize=8,loc='lower right')
    axes[0,2].legend(handles=[Line2D([0],[0],color=c,label=l) for c,l in [('#c06a20','Initially higher reception'),('#2267b3','Initially lower reception')]]+[Line2D([0],[0],color='black',ls=s,label=l) for s,l in [('-','Ligand F'),(':','Perceived signal S')]],fontsize=8,loc='upper right')
    fig.suptitle('Can a brief reception cue establish lasting regulatory differences?\nImposed alternating ±3% cue, time 0–10; full ligand dynamics and unchanged intracellular kinetics',fontsize=14)
    out=root/'figures';out.mkdir(exist_ok=False)
    fig.savefig(out/'ligand-pulse.png',dpi=170);fig.savefig(out/'ligand-pulse.svg');plt.close(fig)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root',type=Path);args=parser.parse_args();plot(args.root)
