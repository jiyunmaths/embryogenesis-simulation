"""Show the registered 2x2 transfer under one local transport law."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def plot(root):
    root=Path(root);reg=json.loads((root/'registration.json').read_text());cfg=reg['protocol'];p=cfg['parameters'];n=cfg['cells']
    r=json.loads((root/'result.json').read_text());scale=np.array([(p['vsg1']+p['vsg2'])/p['kdg'],(p['vsn1']+p['vsn2'])/p['kdn']])
    fig,axes=plt.subplots(2,2,figsize=(12.6,8.7),layout='constrained',sharex=True,sharey=True)
    labels={'local':'local-cue history','well_mixed':'shared-cue history'}
    for row,c in enumerate(cfg['cell_donors']):
        for col,l in enumerate(cfg['ligand_donors']):
            key=f"C-{c}-F-{l}-plus-{cfg['primary_variant']}"
            with np.load(root/'cases'/f'{key}.npz',allow_pickle=False) as z:
                t=z['times'];y=z['state'];x=y[:,:4*n].reshape(len(y),n,4)
            ax=axes[row,col]
            for gene,color in [(0,'#c06a20'),(1,'#2267b3')]:
                ax.plot(t,np.ptp(x[:,:,gene]/scale[gene],axis=1),color=color,lw=2.4)
            ax.axhline(.001,color='#666',ls=':',lw=1);ax.axvspan(80,100,color='#85b89f',alpha=.15,zorder=-1)
            ax.set(xlim=(10,100),ylim=(-.025,1),xlabel='Time after cue withdrawal (absolute model time)',ylabel='G/N range / invariant activity bound')
            ax.grid(alpha=.15)
            outcome=next(o for o in r['outcomes'] if (o['cell_donor'],o['ligand_donor'],o['sign'],o['variant'])==(c,l,'plus',cfg['primary_variant']))
            ax.text(.97,.93,outcome['classification'].upper(),transform=ax.transAxes,ha='right',va='top',fontsize=13,
                color='#247254' if outcome['classification']=='retained' else '#656e75',weight='bold')
            ax.set_title(f'Intracellular donor: {labels[c]}\nLigand donor: {labels[l]}',fontsize=11)
            ax.legend(handles=[Line2D([0],[0],color=color,lw=2,label=label) for color,label in [('#c06a20','G range'),('#2267b3','N range')]],fontsize=9,loc='upper left')
    fig.suptitle('Retention follows intracellular priming in the crossed transfer\nAll combinations: same local transport, equal reception, full ligand dynamics, unchanged kinetics',fontsize=14)
    directory=root/'figures';directory.mkdir(exist_ok=False)
    fig.savefig(directory/'ligand-state-transfer.png',dpi=170);fig.savefig(directory/'ligand-state-transfer.svg');plt.close(fig)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root',type=Path);args=parser.parse_args();plot(args.root)
