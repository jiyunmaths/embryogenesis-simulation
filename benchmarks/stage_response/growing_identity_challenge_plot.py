"""Draw saved, independently qualified formation and local-challenge outcomes."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np

NAMES=['growing-identity-outcomes','growing-identity-preparations','growing-identity-trajectories']
ARMS=[('shared','undivided'),('shared','growing'),('local','undivided'),('local','growing')]
LABELS=['Shared\n16 cells','Shared\n16→32→64','Local\n16 cells','Local\n16→32→64']


def read(path):return json.loads(Path(path).read_text())


def save(fig,root,name):
    for ext in ('png','svg'):fig.savefig(root/(name+'.'+ext),dpi=180,bbox_inches='tight',facecolor='white')
    plt.close(fig)


def load(path):
    with np.load(path,allow_pickle=False) as data:return dict(data)


def plots(root):
    root=Path(root);result=read(root/'result.json');audit=read(root/'independent_audit.json')
    if not (result['complete'] and result['numerical_pass'] and audit['qualified']):
        raise ValueError('Complete independently qualified evidence is required before outcome figures')
    cfg=read(root/'registration.json');P=cfg['populations'];solver=cfg['primary_solver']
    grouped=[next(r for r in result['grouped_rows'] if r['context']==c and r['population']==n
             and r['source_clock']==0 and r['solver']==solver) for c,n in ARMS]
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
    fig,axes=plt.subplots(1,2,figsize=(14,5.8))
    for ri,color in [(0,'#377b85'),(1,'#c1d7da')]:
        values=[next(r['capacity_opposing_count'] for r in result['prefix_observations'][f'{c}-{n}']['rows']
                     if r['source_clock']==ri and r['condition']=='noise_on') for c,n in ARMS]
        bars=axes[0].bar(np.arange(4)+(ri-.5)*.28,values,width=.26,color=color,label='Fine h' if ri==0 else 'Coarse 2h')
        for b,v in zip(bars,values):axes[0].text(b.get_x()+b.get_width()/2,v+.18,str(v),ha='center',fontsize=9)
    axes[0].set(xticks=range(4),xticklabels=LABELS,ylim=(0,P+4),ylabel=f'Preparations / {P}',
                title='A  Capacity-opposing profiles at both 90 and 100')
    axes[0].legend(frameon=False,ncol=2,loc='upper center')
    fields=['eligible_count','effective_instruction_count','recovered_count','persistent_instruction_count']
    for offset,field,color,label in zip([-.3,-.1,.1,.3],fields,
        ['#9ba9ae','#ca8017','#377b85','#78618c'],['Prefix target','Verified G→N switch','Regenerated G return','Persistent regenerated N']):
        values=[r[field] for r in grouped];bars=axes[1].bar(np.arange(4)+offset,values,width=.18,color=color,label=label)
        for b,v in zip(bars,values):axes[1].text(b.get_x()+b.get_width()/2,v+.18,str(v),ha='center',fontsize=8)
    axes[1].set(xticks=range(4),xticklabels=LABELS,ylim=(0,P+6),ylabel=f'All preparations / {P}',
                title='B  Target availability and responses; fine-source '+solver)
    axes[1].legend(frameon=False,fontsize=8,ncol=2,loc='upper center')
    fig.suptitle('Formation, actual instruction and behavior after withdrawal',fontsize=15)
    fig.text(.5,.015,'All preparations remain visible. A G target alone is not opposing formation; failed induction is not evidence of resistance.',ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.065,1,.93));save(fig,root,NAMES[0])

    categories=['no_prefix_target','ineffective_or_noncausal_instruction','regenerated_G_recovery','persistent_regenerated_N','mixed_or_unresolved']
    colors=['#e3e7e9','#e5c5ac','#377b85','#78618c','#bcc496']
    matrix=[]
    for c,n in ARMS:
        selected=[next(r for r in result['rows'] if (r['context'],r['population'],r['source_clock'],r['solver'],r['preparation'])==(c,n,0,solver,pi)) for pi in range(P)]
        matrix.append([categories.index(r['category']) for r in selected])
    fig,ax=plt.subplots(figsize=(13,4.9));ax.imshow(matrix,cmap=ListedColormap(colors),vmin=0,vmax=4,aspect='auto')
    ax.set(xticks=range(P),xticklabels=range(P),yticks=range(4),yticklabels=[s.replace('\n','; ') for s in LABELS],
           xlabel='Preparation ID: individual cells and descendants are not replicates',
           title='Every preparation, including absent targets and unsuccessful challenges')
    legend=['No prefix G target','Ineffective / noncausal switch','Regenerated G recovery','Persistent regenerated N','Mixed / unresolved']
    fig.legend(handles=[Patch(color=c,label=s) for c,s in zip(colors,legend)],loc='lower center',ncol=3,frameon=False,fontsize=9,bbox_to_anchor=(.5,.045))
    fig.text(.5,.01,'Fine-source '+solver+' categories; source-clock and solver disagreements remain explicit qualification gates.',ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.19,1,.99));save(fig,root,NAMES[1])

    fig,axes=plt.subplots(2,2,figsize=(13,8.6));B=np.array([2.202,1.856]);index=read(root/'case_index.json')
    for ax,(c,n),row,label in zip(axes.ravel(),ARMS,grouped,LABELS):
        ids=row['eligible_ids'];ax.axvspan(100,150,color='#e5c5ac',alpha=.4)
        if n=='growing':ax.axvline(125,color='#555555',lw=.8,ls=':')
        if not ids:
            ax.text(.5,.5,'No prefix-eligible target',transform=ax.transAxes,ha='center',va='center')
            ax.set(title=label.replace('\n','; '),xlim=(85,205),ylim=(0,1.2));continue
        pi=int(ids[0]);prefix=load(root/f'prefix-{c}-{n}.npz')
        target=int(load(root/'targets100.npz')[f'{c}-{n}'][pi]);pre=prefix['window_GN'][0,:,0,pi,target]/B
        for cue,style in [('sham','--'),('pulse','-')]:
            record=next(r for r in index if (r['context'],r['population'],r['source_clock'],r['pi'],r['cue'],r['solver'])==(c,n,0,pi,cue,solver))
            case=load(root/record['file']);means=[];low=[];high=[]
            for wi in range(3):
                mask=np.asarray(case[f'w{wi}_target'],bool);values=case[f'w{wi}_GN'][mask]/B
                means.append(np.average(values,axis=0,weights=case[f'w{wi}_capacities'][mask]));low.append(values.min(0));high.append(values.max(0))
            allmeans=np.vstack([pre,means]);times=[90,100,150,175,200]
            for j,color in [(0,'#207aa5'),(1,'#ca8017')]:
                ax.plot(times,allmeans[:,j],style,color=color,lw=1.6,label=('G' if j==0 else 'N')+' '+cue)
                if cue=='pulse':ax.fill_between([150,175,200],np.array(low)[:,j],np.array(high)[:,j],color=color,alpha=.12)
        ax.set(title=label.replace('\n','; ')+f'; preparation {pi}, current target {target}',xlim=(85,205),ylim=(0,1.2),
               xlabel='Model time; pulse 100–150',ylabel='Normalized ten-unit G / N means')
    handles,labels=next(((ax.get_legend_handles_labels()) for ax in axes.ravel() if ax.get_legend_handles_labels()[0]),([],[]))
    if handles:fig.legend(handles,labels,loc='lower center',ncol=4,frameon=False,bbox_to_anchor=(.5,.045))
    fig.suptitle('First prefix-eligible target in each arm; outcome does not select examples',fontsize=14)
    fig.text(.5,.01,'One illustration per arm, not an ensemble. Shading spans daughter profiles. These are compartment splits, not 3D mechanics.',ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.11,1,.94));save(fig,root,NAMES[2])
    return NAMES


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root')
    print(json.dumps(plots(parser.parse_args().root)))
