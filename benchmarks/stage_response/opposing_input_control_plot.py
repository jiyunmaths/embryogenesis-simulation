"""Plot registered opposing-input readouts from saved arrays only."""
import argparse,json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def plot(root):
    root=Path(root);cfg=json.loads((root/'registration.json').read_text())['protocol'];n=cfg['cells'];v=cfg['primary_variant']
    def load(key):
        with np.load(root/'cases'/f'{key}-plus-{v}.npz') as d:return {k:d[k] for k in d.files}
    ref=load('native');B=np.array([2.202,1.856,5.6,1.]);r=ref['state'][:,:4*n].reshape(-1,n,4);t=ref['times'];ids=cfg['targets_plus']
    fig,axs=plt.subplots(2,3,figsize=(12,6.8),sharex=True)
    colors={'native':'#777777','bounded_opposing':'#0072B2','saturated_opposing':'#D55E00'}
    labels={'native':'Native','bounded_opposing':'Closed-pool bound','saturated_opposing':'Ideal saturation'}
    for arm in colors:
        d=load(arm);x=d['state'][:,:4*n].reshape(-1,n,4)
        for row,(site,opp) in enumerate(zip(ids,ids[::-1])):
            for col in [0,1]:axs[row,col].plot(t,x[:,site,col]/B[col],color=colors[arm],label=labels[arm],lw=1.7)
            D0=np.sqrt(np.mean(((x[:,site]-r[:,site])/B)**2,1));D1=np.sqrt(np.mean(((x[:,site]-r[:,opp])/B)**2,1))
            axs[row,2].plot(t,D0-D1,color=colors[arm],lw=1.7)
    for row,(site,opp) in enumerate(zip(ids,ids[::-1])):
        for col in [0,1]:
            axs[row,col].plot(t,r[:,opp,col]/B[col],'--',color='#009E73',lw=1,label='Opposite native reference')
            axs[row,col].plot(t,(r[:,site,col]+r[:,opp,col])/(2*B[col]),':',color='black',lw=.9,label='Reference midpoint')
        axs[row,2].axhline(.01,color='black',ls=':',lw=1)
        axs[row,0].set_ylabel(f'Site {site}: '+('initially G-rich' if r[0,site,0]>r[0,opp,0] else 'initially N-rich')+'\nNormalized activity')
        for ax in axs[row]:ax.axvspan(260,280,color='#999999',alpha=.12);ax.grid(alpha=.15);ax.spines[['top','right']].set_visible(False)
    for ax,title in zip(axs[0],['G / G bound','N / N bound','Opposite-nearer profile margin']):ax.set_title(title,fontsize=11)
    for ax in axs[1]:ax.set_xlabel('Model time (arbitrary units)')
    axs[0,0].legend(fontsize=7,loc='best');axs[0,2].text(.03,.32,'Switching requires both markers\nand profile margin throughout 260–280',transform=axs[0,2].transAxes,fontsize=8)
    fig.suptitle('Opposing-input controls — provisional: four numerical gates failed',fontsize=14)
    fig.text(.5,.015,'Fixed 32-node graph; full actual ligand dynamics. Saturation is an ideal pathway intervention, not a calibrated dose.',ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.035,1,.95));folder=root/'figures';folder.mkdir(exist_ok=True)
    fig.savefig(folder/'opposing-input-control.png',dpi=170);fig.savefig(folder/'opposing-input-control.pdf');plt.close(fig)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);plot(p.parse_args().root)
