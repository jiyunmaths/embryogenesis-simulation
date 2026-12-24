"""Figures from the registered cohort summaries; no selected outcome search."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def plot(root):
    root=Path(root);cfg=json.loads((root/'registration.json').read_text());r=json.loads((root/'result.json').read_text())
    lookup={(row['amplitude'],row['omega'],row['context']):row for row in r['rows']}
    colors=['#6a737d','#226b9b','#c66231']
    names=['Fluctuations off','Omega 300','Omega 100']
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
    fig,axes=plt.subplots(1,3,figsize=(12,4.7),sharey=True,constrained_layout=True)
    for ci,context in enumerate(cfg['contexts']):
        axis=axes[ci]
        for li,omega in enumerate(cfg['omega_levels']):
            rows=[lookup[(a,omega,context)] for a in cfg['initial_amplitudes']]
            y=np.array([row['steps'][0]['retained_fraction'] for row in rows]);interval=np.array([row['steps'][0]['retained_wilson95'] for row in rows])
            x=np.array(cfg['initial_amplitudes'])+(li-1)*.017
            errors=np.array([y-interval[:,0],interval[:,1]-y])
            if errors.min() < -1e-12:raise ValueError('Invalid stored probability interval')
            axis.errorbar(x,y,yerr=np.maximum(errors,0.),fmt='o-',c=colors[li],label=names[li],capsize=3,ms=5)
            coarse=np.array([row['steps'][1]['retained_fraction'] for row in rows])
            axis.scatter(x,coarse,s=55,facecolors='none',edgecolors=colors[li],zorder=4)
        axis.axhline(.25,c='#bbbbbb',ls=':',lw=1)
        axis.set(title=context.replace('_',' '),xlabel='Initial spread alpha',ylim=(-.03,1.05),xlim=(-.09,.84),xticks=cfg['initial_amplitudes'])
    axes[0].set_ylabel('Retained opposing-pattern fraction')
    handles,legendlabels=axes[0].get_legend_handles_labels()
    fig.legend(handles,legendlabels,loc='outside lower center',ncol=3,frameon=False)
    fig.suptitle('Opposing profiles observed at 100, 150 and 200 after noise stops at 100\n24 paired preparations; bars: Wilson 95% intervals; hollow circles: coarse timestep',fontsize=12)
    for ext in ['png','svg']:fig.savefig(root/('formation-patterns.'+ext),dpi=180)
    plt.close(fig)
    palette=['#7552a2','#dfae37','#3b9a9e','#b8bdc5'];labels=['N band','G band','Coactive','Other']
    fig,axes=plt.subplots(3,3,figsize=(12,9),sharey=True,constrained_layout=True)
    for ai,a in enumerate(cfg['initial_amplitudes']):
        for li,w in enumerate(cfg['omega_levels']):
            axis=axes[ai,li];base=np.zeros(3)
            values=np.array([lookup[(a,w,c)]['steps'][0]['band_fractions'][-1] for c in cfg['contexts']])
            for bi,label in enumerate(labels):
                axis.bar(np.arange(3),values[:,bi],bottom=base,color=palette[bi],label=label,width=.62)
                base+=values[:,bi]
            for ci,c in enumerate(cfg['contexts']):
                count=lookup[(a,w,c)]['steps'][0]['retained_count']
                axis.text(ci,1.025,f'{count}/24',ha='center',fontsize=9)
            axis.set(xticks=np.arange(3),xticklabels=['Shared','Ring','Degree 6'],ylim=(0,1.14))
            if ai==0:axis.set_title(names[li])
            if li==0:axis.set_ylabel(f'alpha={a:g}\nMean cell-band fraction')
    handles,legendlabels=axes[0,0].get_legend_handles_labels()
    fig.legend(handles,legendlabels,loc='outside lower center',ncol=4,frameon=False)
    fig.suptitle('Cell profiles at 200, after a 100-unit noise-free chase\nLabels above bars: preparations retaining an opposing pattern; bands are not calibrated cell fates',fontsize=12)
    for ext in ['png','svg']:fig.savefig(root/('formation-composition.'+ext),dpi=180)
    plt.close(fig)
    # A fixed illustrated condition chosen before full outcomes: strongest initial spread/noise.
    fig,axes=plt.subplots(1,3,figsize=(11,4.3),constrained_layout=True)
    images=[]
    for ci,c in enumerate(cfg['contexts']):
        row=lookup[(cfg['initial_amplitudes'][-1],cfg['omega_levels'][-1],c)]
        counts=np.array(row['steps'][0]['transitions_100_to_200']).sum(0)
        totals=counts.sum(1);fraction=np.divide(counts,totals[:,None],out=np.zeros_like(counts,float),where=totals[:,None]>0)
        im=axes[ci].imshow(fraction,vmin=0,vmax=1,cmap='Blues');images.append(im)
        for before in range(4):
            for after in range(4):
                axes[ci].text(after,before,str(counts[before,after]),ha='center',va='center',color='white' if fraction[before,after]>.6 else '#222222',fontsize=9)
        axes[ci].set(xticks=range(4),yticks=range(4),xticklabels=['N','G','C','Other'],yticklabels=[f'{label} (n={n})' for label,n in zip(labels,totals)],
                     xlabel='Band at 200',title=c.replace('_',' '))
    axes[0].set_ylabel('Band at 100')
    fig.colorbar(images[0],ax=axes,shrink=.7,label='Within-row cell transition fraction')
    fig.suptitle('Cell-level transitions during the noise-free chase: alpha=0.75, Omega=100\nNumbers are cell counts across the 24 preparations; cells are not independent replicates',fontsize=12)
    for ext in ['png','svg']:fig.savefig(root/('formation-transitions.'+ext),dpi=180)
    plt.close(fig)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root');plot(parser.parse_args().root)
