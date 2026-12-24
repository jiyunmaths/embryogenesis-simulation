"""Fixed figures for independently qualified history and recovery controls."""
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

NAMES=['identity-feedback-history','identity-feedback-recovery','identity-feedback-effects']


def save(fig,root,name):
    for ext in ('png','svg'):fig.savefig(root/(name+'.'+ext),dpi=180,bbox_inches='tight',facecolor='white')
    plt.close(fig)


def plots(root):
    root=Path(root)
    result=json.loads((root/'result.json').read_text());audit=json.loads((root/'independent_audit.json').read_text())
    if not(result['complete'] and result['numerical_pass'] and audit['qualified']):
        raise ValueError('Complete independently qualified evidence required for outcome figures')
    history=json.loads((root/'history_replay/result.json').read_text())
    recovery=json.loads((root/'recovery/result.json').read_text())
    cfg=json.loads((root/'registration.json').read_text())
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
    roles=['donor_closed_shared','self_replay','cross_replay','common']
    labels=['Closed shared','Self replay\nvalidation','Paired cross replay','Fixed S0']
    fig,axes=plt.subplots(1,2,figsize=(14,5.6))
    for ci in range(2):
        values=[next(r['retained_opposing_count'] for r in history['observations'][role]['rows']
                     if r['source_clock']==ci and r['condition']=='noise_on') for role in roles]
        bars=axes[0].bar(np.arange(4)+(ci-.5)*.28,values,width=.26,
            color='#377b85' if ci==0 else '#c1d7da',label='Fine h' if ci==0 else 'Coarse 2h')
        for bar,value in zip(bars,values):axes[0].text(bar.get_x()+bar.get_width()/2,value+.2,str(value),ha='center')
    axes[0].set(xticks=range(4),xticklabels=labels,ylim=(0,26),ylabel='Retained opposing preparations / 24',
                title='A  Opposition at windows 100, 150 and 200')
    axes[0].legend(frameon=False)
    for j,role in enumerate(roles):
        row=next(r for r in history['observations'][role]['rows'] if r['source_clock']==0 and r['condition']=='noise_on')
        bottom=0.
        for name,color in [('N','#ca8017'),('G','#207aa5'),('C','#9ba9ae'),('Other','#6f627c')]:
            value=row['final_profile_counts'][name]/384
            axes[1].bar(j,value,bottom=bottom,color=color,label=name if j==0 else None)
            if value>.07:axes[1].text(j,bottom+value/2,f'{100*value:.1f}%',ha='center',va='center',fontsize=9)
            bottom+=value
    axes[1].set(xticks=range(4),xticklabels=labels,ylim=(0,1.13),ylabel='Fraction of all 384 recipient cells',
                title='B  Endpoint composition; fine step')
    axes[1].legend(frameon=False,ncol=4,loc='upper center')
    fig.suptitle('Formation under closed or independently generated signal histories',fontsize=15)
    fig.text(.5,.015,'24 receivers, 12 independent donor–recipient pair clusters. Self replay is validation; crossed reception is externally driven.',ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.055,1,.93));save(fig,root,NAMES[0])

    contexts=['restore_birth','restore_no_birth','maintain_birth','maintain_no_birth']
    clabels=['Restore + birth','Restore, no birth','Maintain + birth','Maintain, no birth']
    primary=[next(r for r in recovery['rows'] if r['source_clock']==0 and r['solver']=='Radau' and r['context']==ctx) for ctx in contexts]
    fig,axes=plt.subplots(2,1,figsize=(13,8.8),gridspec_kw={'height_ratios':[1,.85]})
    offsets=[-.23,0,.23]
    for offset,field,color,label in zip(offsets,['G_eligible_band_recovery','G_eligible_return','G_eligible_regenerated_return'],
        ['#9ba9ae','#207aa5','#377b85'],['Original band','Band + sham proximity','Also regenerated']):
        values=[r[field] for r in primary];bars=axes[0].bar(np.arange(4)+offset,values,width=.22,color=color,label=label)
        for bar,value in zip(bars,values):axes[0].text(bar.get_x()+bar.get_width()/2,value+.12,str(value),ha='center',fontsize=9)
    axes[0].set(xticks=range(4),xticklabels=clabels,ylim=(0,10),ylabel='Families / 8 prefix-eligible G origins',
                title='A  Whole-family recovery at both 150 and 200; fine-source Radau')
    axes[0].legend(frameon=False,ncol=3,loc='upper center')
    matrix=[]
    for ctx in contexts:
        values=[]
        for pi in range(24):
            records=[recovery['records'][f'c{ci}-{pi:02d}-{ctx}-{solver}'] for ci in range(2) for solver in cfg['recovery']['solvers']]
            eligible=records[0]['G_risk_count']>0
            values.append(2 if eligible and all(r['G_preparation_flag'] for r in records) else (1 if eligible else 0))
        matrix.append(values)
    axes[1].imshow(matrix,cmap=ListedColormap(['#e3e7e9','#e9c3ad','#377b85']),vmin=0,vmax=2,aspect='auto')
    axes[1].set(xticks=range(24),xticklabels=range(24),yticks=range(4),yticklabels=clabels,
                xlabel='All 24 preparation IDs; primary effect units are the seven prefix-eligible preparations',
                title='B  Preparation criterion at both source clocks and both solvers')
    fig.legend(handles=[Patch(color='#e3e7e9',label='No eligible G family'),Patch(color='#e9c3ad',label='Eligible, criterion fails'),
                        Patch(color='#377b85',label='Eligible, all families return and regenerate')],
               loc='lower center',ncol=3,bbox_to_anchor=(.5,.046),frameon=False,fontsize=9)
    fig.suptitle('Contact restoration crossed with the second division',fontsize=15)
    fig.text(.5,.01,'All arms start from exact time-100 checkpoints. Graph rearrangement is not physical motion; birth changes partition, capacity and transport.',ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.11,1,.93));save(fig,root,NAMES[1])

    terms=['restore_birth-maintain_birth','restore_no_birth-maintain_no_birth',
           'restore_birth-restore_no_birth','maintain_birth-maintain_no_birth','restoration_x_birth']
    tlabels=['Restoration with birth','Restoration without birth','Birth after restoration','Birth with rearranged contacts','Restoration × birth']
    fig,ax=plt.subplots(figsize=(11.5,6.1))
    for shift,scope,color,label in [(-.12,'prefix_risk_primary','#377b85','Primary: seven eligible preparations'),
                                  (.12,'all24_secondary','#9ba9ae','Secondary: all 24 preparations')]:
        rows=[next(r for r in recovery['paired_effects'] if r['source_clock']==0 and r['solver']=='Radau'
                   and r['analysis']==scope and r['contrast']==term) for term in terms]
        ax.errorbar([r['paired_mean'] for r in rows],np.arange(5)+shift,
                    xerr=[2*r['paired_SE'] for r in rows],fmt='o',color=color,capsize=3,label=label)
    ax.axvline(0,color='#333333',lw=.8)
    ax.set(yticks=range(5),yticklabels=tlabels,xlabel='Paired difference in preparation criterion; bars show ±2 descriptive SE',
           title='Recovery effects: eligibility and unconditional prevalence kept separate')
    ax.invert_yaxis();ax.legend(frameon=False,loc='best');ax.grid(axis='x',alpha=.15)
    fig.text(.5,.015,'Fixed risk set precedes intervention. These operational summaries are not confidence intervals or equivalence tests. No eligible N recovery contrast exists.',ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.07,1,.99));save(fig,root,NAMES[2])
    return NAMES


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root')
    print(json.dumps(plots(parser.parse_args().root)))
