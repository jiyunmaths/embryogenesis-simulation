"""Compare original and refined cross-method errors using saved trajectories only."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def plot(root):
    root=Path(root);reg=json.loads((root/'registration.json').read_text());cfg=reg['protocol'];old=Path(reg['correction']['parent_root']);p=cfg['parameters'];lp=cfg['ligand_parameters'];n=cfg['cells'];r=json.loads((root/'result.json').read_text())
    B=np.array([(p['vsg1']+p['vsg2'])/p['kdg'],(p['vsn1']+p['vsn2'])/p['kdn'],(p['vsfr1']+p['vsfr2'])/p['kdfr'],1.]);Fmax=max(cfg['initial_ligand_concentration'],(lp['basal']+lp['vsf']*B[1]**lp['z']/(lp['Kaf']**lp['z']+B[1]**lp['z']))/lp['kdf']);scale=np.r_[np.tile(B,n),Fmax]
    def full(folder,variant):
        stem=f'well_mixed-a0250-s11005-{variant}'
        with np.load(folder/'cases'/(stem+'-prefix.npz')) as d:t=d['times'];y=d['state']
        with np.load(folder/'cases'/(stem+'-suffix.npz')) as d:return np.r_[t,d['times'][1:]],np.concatenate([y,d['state'][1:]])
    fig,axs=plt.subplots(1,2,figsize=(10,4.2))
    for folder,label,color in [(old,'Original methods','#D55E00'),(root,'Refined methods','#0072B2')]:
        t,a=full(folder,'BDF');_,b=full(folder,'Radau');e=np.max(abs(a[:,:4*n+1]-b[:,:4*n+1])/scale,1)
        for ax in axs:ax.semilogy(t,np.where(e>0,e,np.nan),label=label,color=color,lw=1.5)
    for ax in axs:
        ax.axhline(cfg['limits']['normalized_path'],color='black',ls='--',label='Unchanged acceptance limit',lw=1);ax.set_xlabel('Model time');ax.grid(alpha=.2);ax.spines[['top','right']].set_visible(False)
    axs[0].axvspan(80,100,color='#999999',alpha=.12);axs[0].set_title('Complete trajectory');axs[0].set_ylabel('Maximum bound-normalized BDF–Radau difference');axs[0].legend(fontsize=8)
    axs[1].set_xlim(30,50);axs[1].set_title('Transition window')
    status='passes' if r['numerical_checks_passed'] else 'fails'
    fig.suptitle('Single-condition refinement '+status+': shared pool, 2.5%, seed 11005',fontsize=12)
    fig.text(.5,.015,'Scientific inputs and thresholds unchanged. Four new segments; all other conditions are referenced from the original matrix.',ha='center',fontsize=8)
    fig.tight_layout(rect=(0,.05,1,.94));folder=root/'figures';folder.mkdir(exist_ok=True)
    for ext in ['png','pdf']:fig.savefig(folder/('formation-refinement.'+ext),dpi=170)
    plt.close(fig)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root',type=Path);plot(parser.parse_args().root)
