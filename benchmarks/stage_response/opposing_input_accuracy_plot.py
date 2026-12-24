"""Saved-path comparison of original and corrected BDF positive-log errors."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def plot(root):
    root=Path(root);reg=json.loads((root/'registration.json').read_text());parent=Path(reg['correction']['parent_root']);cfg=reg['protocol'];n=cfg['cells']
    fig,axs=plt.subplots(1,2,figsize=(10,4),sharey=True)
    for ax,arm,title in zip(axs,['bounded_opposing','saturated_opposing'],['Closed-pool-bound input','Ideal saturation input']):
        with np.load(root/'cases'/f'{arm}-plus-Radau_tighter.npz') as d:z=d['state'][:,:5*n];c=d['capacities'];Fmax=float(d['upper_signal']);t=d['times']
        bounds=np.r_[np.tile([2.202,1.856,5.6,1.],n),c*Fmax]
        for folder,label,color in [(parent,'Original BDF: atol 1e-12','#D55E00'),(root,'Corrected BDF: atol 1e-15','#0072B2')]:
            with np.load(folder/'cases'/f'{arm}-plus-BDF_original.npz') as d:y=d['state'][:,:5*n]
            mask=(y>cfg['limits']['log_floor']*bounds)&(z>cfg['limits']['log_floor']*bounds)
            error=np.zeros_like(y);error[mask]=abs(np.log(y[mask])-np.log(z[mask]));maximum=error.max(1)
            ax.semilogy(t,np.where(maximum>0,maximum,np.nan),color=color,label=label,lw=1.2)
        ax.axhline(cfg['limits']['positive_log_path'],color='black',ls='--',lw=1,label='Unchanged 1e-5 acceptance limit')
        ax.set_title(title);ax.set_xlabel('Model time (arbitrary units)');ax.grid(alpha=.2);ax.spines[['top','right']].set_visible(False)
    axs[0].set_ylabel('Maximum eligible absolute log error\nagainst tighter Radau');axs[0].legend(fontsize=8,loc='best')
    fig.suptitle('Four-case numerical correction; scientific inputs unchanged')
    fig.text(.5,.015,'Plus orientation shown. Same eligibility floor (1e-8 of invariant bounds); both orientations are audited.',ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.05,1,.94));folder=root/'figures';folder.mkdir(exist_ok=True)
    for ext in ['png','pdf']:fig.savefig(folder/('opposing-input-accuracy.'+ext),dpi=170)
    plt.close(fig)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root',type=Path);plot(parser.parse_args().root)
