"""Plot the fixed 16-to-32 graph pilot; activities, not biological fate labels."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def plot(root):
    root=Path(root);cfg=json.loads((root/'registration.json').read_text())['protocol']
    r=json.loads((root/'result.json').read_text());p=cfg['parameters']
    scale=np.array([(p['vsg1']+p['vsg2'])/p['kdg'],(p['vsn1']+p['vsn2'])/p['kdn']])
    titles={'undivided':'Undivided control: 16 cells','lifted':'Exact-transport division control: 32 cells',
            'ring_inherit':'Refined ring + copied activities: 32 cells','ring_erased':'Refined ring + erased activities: 32 cells'}
    fig,axes=plt.subplots(2,2,figsize=(12.8,8.8),layout='constrained',sharex=True,sharey=True)
    for arm,ax in zip(cfg['arms'],axes.ravel()):
        key=f"{arm}-plus-{cfg['primary_variant']}"
        with np.load(root/'cases'/f'{key}.npz',allow_pickle=False) as z:
            t=z['times'];y=z['state'];n=len(z['capacities']);cells=y[:,:4*n].reshape(len(y),n,4)
        for gene,color,name in [(0,'#c06a20','G range'),(1,'#2267b3','N range')]:
            ax.plot(t,np.ptp(cells[:,:,gene]/scale[gene],axis=1),color=color,lw=2.4,label=name)
        ax.axhline(.001,color='#666',ls=':',lw=1);ax.axvspan(170,190,color='#85b89f',alpha=.15,zorder=-1)
        label='RETAINED' if arm!='ring_erased' else 'NO RECONSTRUCTION'
        ax.text(.97,.92,label,transform=ax.transAxes,ha='right',va='top',fontsize=11,
                color='#247254' if arm!='ring_erased' else '#656e75',weight='bold')
        eigen=r['spectra'][arm]['inherited_motif_eigenvalue']
        ax.set_title(titles[arm]+f'\nDonor-motif transport eigenvalue = {eigen:.2f}',fontsize=11)
        ax.set(xlim=(100,190),ylim=(-.025,1),xlabel='Time (model units; cleavage at 100)',
               ylabel='G/N range / invariant activity bound')
        ax.grid(alpha=.15);ax.legend(loc='upper left',fontsize=8)
    fig.suptitle('Copied regulatory differences persist through one conservative graph cleavage\nFull ligand dynamics; fixed total capacity 16; equal reception; daughter activity copying is imposed',fontsize=13)
    out=root/'figures';out.mkdir(exist_ok=False)
    fig.savefig(out/'graph-cleavage.png',dpi=170);fig.savefig(out/'graph-cleavage.svg');plt.close(fig)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);args=p.parse_args();plot(args.root)
