"""Fixed outcome views, released only after independent qualification."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np

from benchmarks.stage_response.communication_identity import write

NAMES = ['communication-identity-formation', 'communication-identity-causal',
         'communication-identity-ligand-transients']


def save(fig, root, name):
    fig.savefig(root/(name+'.png'),dpi=180,bbox_inches='tight',facecolor='white')
    fig.savefig(root/(name+'.svg'),bbox_inches='tight',facecolor='white')
    plt.close(fig)


def plots(root):
    root=Path(root)
    result=json.loads((root/'result.json').read_text())
    audit=json.loads((root/'independent_audit.json').read_text())
    if not (result['complete'] and result['numerical_pass'] and audit['qualified']):
        raise ValueError('Complete independently qualified evidence required for outcome plots')
    cfg=json.loads((root/'registration.json').read_text())
    formation=json.loads((root/'formation/result.json').read_text())
    causal=json.loads((root/'causal/result.json').read_text())
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                         'svg.fonttype':'none'})
    contexts=cfg['formation']['contexts']; labels=['Shared','Local','Autocrine','Fixed S0']
    colors=['#ca8017','#207aa5','#9ba9ae','#6f627c']
    fig,axes=plt.subplots(2,2,figsize=(13,9.5),gridspec_kw={'height_ratios':[1,1.15]})
    a,b=axes[0]
    for ci in range(2):
        values=[next(r['retained_opposing_count'] for r in formation['observations'][c]['rows']
                     if r['source_clock']==ci and r['condition']=='noise_on') for c in contexts]
        bars=a.bar(np.arange(4)+(ci-.5)*.28,values,width=.26,
                   color='#377b85' if ci==0 else '#c1d7da',edgecolor='#377b85',
                   label='Fine h' if ci==0 else 'Coarse 2h')
        for bar,value in zip(bars,values):a.text(bar.get_x()+bar.get_width()/2,value+.25,str(value),ha='center',fontsize=9)
    a.set(xticks=range(4),xticklabels=labels,ylim=(0,26),ylabel='Preparations out of all 24',
          title='A  Retained opposition across 100/150/200 windows')
    a.legend(frameon=False);a.grid(axis='y',alpha=.15)
    for j,c in enumerate(contexts):
        row=next(r for r in formation['observations'][c]['rows'] if r['source_clock']==0 and r['condition']=='noise_on')
        bottom=0
        for fraction,color,name in zip(row['pooled_band_fractions'][-1],colors,['N','G','Coexpressing','Other']):
            b.bar(j,fraction,bottom=bottom,color=color,label=name if j==0 else None)
            if fraction>.06:b.text(j,bottom+fraction/2,f'{100*fraction:.1f}%',ha='center',va='center',fontsize=9)
            bottom+=fraction
    b.set(xticks=range(4),xticklabels=labels,ylim=(0,1.03),ylabel='Fraction of all source cells',
          title='B  Final composition; fine step, noisy preparations')
    b.legend(frameon=False,fontsize=8,loc='upper right')
    grid=fig.add_subplot(2,1,2);axes[1,0].remove();axes[1,1].remove()
    flags=np.array([formation['observations'][c]['retained_both_clocks'][0] for c in contexts])
    grid.imshow(flags,cmap=ListedColormap(['#e3e7e9','#377b85']),vmin=0,vmax=1,aspect='auto')
    grid.set(xticks=range(24),xticklabels=range(24),yticks=range(4),yticklabels=labels,
             xlabel='Preparation ID; paired contexts, not new cohorts',
             title='C  Both-step retained opposition; every preparation remains included')
    fig.suptitle('Formation: communication contexts under identical random streams',fontsize=15)
    fig.text(.5,.008,'Shared is the immutable parent result; its recomputation validates the new kernel. Cells, clocks and contexts are nested observations.',ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.035,1,.95));save(fig,root,NAMES[0])

    modes=cfg['causal']['mechanism_modes'];mlabels=['Local replay','Local mean','Local floor','Shared replay']
    fig,axes=plt.subplots(1,3,figsize=(15,5.7))
    for xi,mode in enumerate(modes):
        row=next(r for r in causal['rows'] if r['source_clock']==0 and r['solver']=='Radau' and r['context']==mode)
        for offset,label,color in [(-.14,'G','#207aa5'),(.14,'N','#ca8017')]:
            den=row[label+'_stable_origins'];value=row[label+'_regenerated_retention']
            axes[0].bar(xi+offset,value/den,width=.26,color=color,label=label+' origins' if xi==0 else None)
            axes[0].text(xi+offset,value/den+.025,f'{value}/{den}',ha='center',fontsize=8)
    axes[0].set(xticks=range(4),xticklabels=mlabels,ylim=(0,1.14),ylabel='Conditional fraction of stable origins',
                title='A  Regenerated retention; primary fine-source Radau')
    axes[0].legend(frameon=False,fontsize=8);axes[0].tick_params(axis='x',rotation=20)
    robust={r['context']:r['both_source_and_solver_count'] for r in causal['robust_rows']}
    bars=axes[1].bar(range(4),[robust[m] for m in modes],color='#377b85')
    for bar,mode in zip(bars,modes):axes[1].text(bar.get_x()+bar.get_width()/2,robust[mode]+.2,str(robust[mode]),ha='center')
    axes[1].set(xticks=range(4),xticklabels=mlabels,ylim=(0,26),ylabel='Preparations out of all 24',
                title='B  Full source-formation + retention conjunction')
    axes[1].tick_params(axis='x',rotation=20)
    matrix=[]
    for mode in modes:
        matrix.append([all(causal['records'][f'c{ci}-{pi:02d}-{mode}-undivided-{s}']['preparation_qualified']
                           for ci in range(2) for s in cfg['causal']['solvers']) for pi in range(24)])
    axes[2].imshow(matrix,cmap=ListedColormap(['#e3e7e9','#377b85']),vmin=0,vmax=1,aspect='auto')
    axes[2].set(xticks=range(0,24,3),xticklabels=range(0,24,3),yticks=range(4),yticklabels=mlabels,
                xlabel='Preparation ID',title='C  Both clocks and both solvers')
    fig.suptitle('Causal receptor controls: physical local ligand continues in every receiver',fontsize=15)
    fig.text(.5,.015,'Undivided only. Native/shared replays validate expected identities. Mean/floor are externally driven reception interventions, not autonomous populations.',ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.065,1,.92));save(fig,root,NAMES[1])

    diagnostics=json.loads((root/'diagnostics/result.json').read_text())
    arrays=np.load(root/'diagnostics/arrays.npz',allow_pickle=False)
    fig,axes=plt.subplots(1,2,figsize=(13,5.7))
    primary=[r for r in diagnostics['records'] if r['source_clock']==0 and r['solver']=='Radau' and r['source_band']==1]
    for r in primary:
        stem=f'c0-{r["preparation"]:02d}-local-undivided-Radau'
        color='#207aa5' if r['retained_registered_windows'] else '#ca8017'
        axes[0].plot(arrays['times'],arrays[stem+'_F'][:,r['ancestor']],color=color,alpha=.22,lw=.65)
        ex=r['own_fold_exposure']
        axes[1].scatter(ex['sampled_both_endpoints_below_duration'],ex['minimum'],color=color,s=24,alpha=.65)
    for ax in axes:
        ax.axhline(diagnostics['g_fold'],color='#333333',ls='--',lw=.9,label='Equilibrium G fold')
        ax.axhline(diagnostics['signal_floor'],color='#6f627c',ls=':',lw=.9,label='Existing 0.056 cue')
        ax.grid(alpha=.15)
    axes[0].set(xlabel='Elapsed model time',ylabel='Local physical ligand / receptor input',
                title='A  All 50 stable G origins; previous qualified paths')
    axes[1].set(xlabel='Sum of sample intervals with both endpoints below fold',ylabel='Minimum sampled local ligand',
                title='B  Crossing alone does not determine lasting loss')
    axes[1].legend(frameon=False,fontsize=9)
    from matplotlib.lines import Line2D
    fig.legend(handles=[Line2D([],[],color='#207aa5',label='Retained at all registered late windows'),
                        Line2D([],[],color='#ca8017',label='Not retained across those windows')],
               loc='lower center',ncol=2,frameon=False,bbox_to_anchor=(.5,.045))
    fig.suptitle('Prior local trajectories: transient support loss and later outcomes',fontsize=15)
    fig.text(.5,.008,'Fine-source Radau; origins nested within 24 preparations. Sample-bracket descriptors are not exact crossing times or rigorous exposure durations.',ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.12,1,.93));save(fig,root,NAMES[2]);arrays.close()
    write(root/'plot_notes.json',dict(figures=NAMES,independently_qualified=True,
        new_integrations=0,new_root_searches=0,new_chemical_preparations=0,
        scope='Fixed comparisons; all24preparations. Causal receivers are externally driven. No 3D movement or new inheritance.'))
    return NAMES


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root')
    args=parser.parse_args();print(json.dumps(plots(args.root)))
