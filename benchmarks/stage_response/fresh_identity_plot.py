"""Qualified all-cell views of fresh formation, common input and inheritance.

No equations are integrated and no successful targets are chosen. All 24
sixteen-progenitor chemical preparations remain visible. Source clocks,
families, descendants, input arms and solvers are nested observations.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
import numpy as np


BAND_COLORS=['#d17a12','#1775a7','#aeb8bd','#515c64']
BAND_NAMES=['Strict N','Strict G','Coexpressing','Other']
PROFILE_COLORS={'G':BAND_COLORS[1],'N':BAND_COLORS[0]}
MARKERS=['o','^']


def read(root):
    cfg=json.loads((root/'registration.json').read_text())
    result=json.loads((root/'result.json').read_text())
    audit=json.loads((root/'independent_audit.json').read_text())
    if not result.get('complete') or not result.get('numerical_pass') or not audit.get('qualified'):
        raise ValueError('Complete independently qualified evidence required before outcome figures')
    with np.load(root/'initial.npz',allow_pickle=False) as data:
        initial={name:data[name] for name in ['stable_codes','source_dt']}
    def case_reader(key):
        with np.load(root/'cases'/(key+'.npz'),allow_pickle=False) as data:
            return {f'w{wi}_{name}':data[f'w{wi}_{name}'] for wi in [1,3] for name in ['GN','ancestor']}
    return cfg,result,initial,case_reader


def save(fig,output,name,notes):
    fig.savefig(output/(name+'.png'),dpi=190,bbox_inches='tight',facecolor='white')
    fig.savefig(output/(name+'.svg'),bbox_inches='tight',facecolor='white')
    plt.close(fig);notes['figures'].append(name)


def plots(cfg,result,initial,output,case_reader):
    output.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
    f,g=cfg['formation'],cfg['garden'];P,n=f['populations'],f['cells']
    if P!=24 or n!=16:raise ValueError('All declared 24 sixteen-cell preparations required')
    clocks=np.asarray(initial['source_dt']);stable=np.asarray(initial['stable_codes'],int)
    formation=result['formation']['classification'];counts=np.asarray(formation['counts'],int)
    retained=np.asarray(formation['retained_opposing'],bool)
    if counts.shape!=(2,3,2,P,4) or stable.shape!=(2,P,n):
        raise ValueError('Both inherited source clocks and all formation windows/cells required')
    mi=list(g['solvers']).index(g['primary_solver'])
    p=cfg['parameters'];B=np.array([(p['vsg1']+p['vsg2'])/p['kdg'],
        (p['vsn1']+p['vsn2'])/p['kdn'],(p['vsfr1']+p['vsfr2'])/p['kdfr'],1.])
    handles=[Line2D([],[],color='#444444',marker=MARKERS[ci],ls='-' if ci==0 else '--',
        markerfacecolor='#444444' if ci==0 else 'white',label=f'Source h={dt:g}') for ci,dt in enumerate(clocks)]
    notes=dict(figures=[],preparations=P,initial_cells=n,source_clocks=clocks.tolist(),primary_solver=g['primary_solver'],
        scope='New chemical preparations beginning with sixteen identical progenitors, not zygote-derived histories. No selected successful target. Source clocks, cells, descendants, conditions and solvers are nested; conditional origin fractions are descriptive and no uncertainty interval treats them as independent histories.',
        formation_individual_source_band_mismatches=len(formation['individual_source_band_mismatches']))

    fig,axes=plt.subplots(2,2,figsize=(12,10.5))
    for condition,ax in enumerate(axes[0]):
        for ci in range(2):
            for band in range(4):
                y=counts[ci,:,condition,:,band]
                center=np.arange(3)+(ci-.5)*.055
                for wi in range(3):
                    jitter=np.linspace(-.05,.05,P)
                    ax.scatter(center[wi]+jitter,y[wi],marker=MARKERS[ci],s=12,
                        facecolors=BAND_COLORS[band] if ci==0 else 'none',edgecolors=BAND_COLORS[band],lw=.5,alpha=.22)
                ax.plot(center,y.mean(1),color=BAND_COLORS[band],ls='-' if ci==0 else '--',
                    marker=MARKERS[ci],ms=4,lw=1,markerfacecolor=BAND_COLORS[band] if ci==0 else 'white')
        ax.set(xticks=range(3),xticklabels=f['readout_times'],ylim=(-.3,16.6),yticks=[0,4,8,12,16],
            xlabel='Formation time (noise ends at 100)',ylabel='Cells per preparation',
            title=f'{"AB"[condition]}  '+('Noise on during 0–100' if condition==0 else 'Matched noise off'))
        ax.grid(axis='y',alpha=.15)
    for ci,ax in enumerate(axes[1]):
        bottom=np.zeros(P)
        for band in range(4):
            values=counts[ci,-1,0,:,band]
            ax.bar(np.arange(P),values,bottom=bottom,color=BAND_COLORS[band],width=.82,lw=0)
            bottom+=values
        good=np.flatnonzero(retained[ci,0]);ax.scatter(good,np.full(len(good),16.45),marker='*',s=30,color='#222222')
        ax.set(xticks=np.arange(0,P,2),xticklabels=np.arange(0,P,2),ylim=(0,17.2),yticks=[0,4,8,12,16],
            xlabel='Preparation ID; all 24 included',ylabel='All sixteen source mothers',
            title=f'{"CD"[ci]}  Final noise-on composition; source h={clocks[ci]:g}')
        ax.grid(axis='y',alpha=.15)
    fig.suptitle('Formation from identical progenitors: all profiles and all preparations',fontsize=15)
    fig.legend(handles=[Patch(color=color,label=name) for color,name in zip(BAND_COLORS,BAND_NAMES)]+handles+
        [Line2D([],[],color='#222222',marker='*',ls='none',label='Opposing formation retained at 100/150/200')],
        loc='lower center',ncol=4,bbox_to_anchor=(.5,.033),frameon=False,fontsize=9)
    fig.text(.5,.008,'Top: every preparation (points) and descriptive means (lines); bottom: complete final cell counts. No clocks or cells enlarge the cohort.',ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.1,1,.95));save(fig,output,'fresh-identity-formation',notes)

    fig,axes=plt.subplots(2,3,figsize=(14,10))
    maximum=1.04;case_cache={}
    for hi,context in enumerate(g['contexts']):
        for ci in range(2):
            for ki,count in enumerate(g['counts']):
                for pi in range(P):
                    key=f'c{ci}-{pi:02d}-{context}-{count}-{g["primary_solver"]}'
                    data=case_reader(key);case_cache[key]=data
                    for row,wi in enumerate([1,3]):
                        xy=np.asarray(data[f'w{wi}_GN'])/B[:2]
                        origin=stable[ci,pi,np.asarray(data[f'w{wi}_ancestor'],int)]
                        maximum=max(maximum,float(xy.max())+.025)
                        for code,color in [(1,PROFILE_COLORS['G']),(0,PROFILE_COLORS['N']),(-1,'#9ca5aa')]:
                            take=origin==code
                            axes[row,hi].scatter(xy[take,0],xy[take,1],marker=MARKERS[ci],s=11 if ki==0 else 9,
                                facecolors=color if ki==0 else 'none',edgecolors=color,lw=.45,alpha=.22)
        for ki,count in enumerate(g['counts']):
            naive=result['naive_controls'][f'naive-{context}-{count}-{g["primary_solver"]}']
            for row,name in enumerate(['exposure_GN','end_GN']):
                xy=np.asarray(naive[name])/B[:2];maximum=max(maximum,float(xy.max())+.025)
                axes[row,hi].scatter(xy[:,0],xy[:,1],marker='*',s=65 if ki==0 else 38,
                    facecolors='black' if ki==0 else 'none',edgecolors='black',lw=.7,alpha=.6,zorder=6)
    for hi,context in enumerate(g['contexts']):
        for row in range(2):
            ax=axes[row,hi]
            ax.add_patch(Rectangle((.8,0),maximum-.8,.1,color=PROFILE_COLORS['G'],alpha=.06,zorder=0))
            ax.add_patch(Rectangle((0,.8),.1,maximum-.8,color=PROFILE_COLORS['N'],alpha=.06,zorder=0))
            ax.set(xlim=(-.02,maximum),ylim=(-.02,maximum),xlabel='Normalized G activity, g',ylabel='Normalized N activity, n',
                title=f'{"ABCDEF"[3*row+hi]}  '+(f'Held input {g["garden_signals"][context]:.5g}, ending 100' if row==0 else f'After return to S0, ending 200\n(previous {context} input)'))
            ax.grid(alpha=.15)
    fig.suptitle('Do formed cells keep different choices under the same input?',fontsize=15)
    legend=[Patch(color=PROFILE_COLORS['G'],label='Measured stable G source origin'),
        Patch(color=PROFILE_COLORS['N'],label='Measured stable N source origin'),
        Patch(color='#9ca5aa',label='Other / not a stable strict source origin'),
        Line2D([],[],color='black',marker='*',ls='none',label='Canonical naive controls'),
        *handles,
        Line2D([],[],color='#555555',marker='o',ls='none',label='Undivided: filled'),
        Line2D([],[],color='#555555',marker='o',mfc='none',ls='none',label='Divided: open')]
    fig.legend(handles=legend,loc='lower center',ncol=4,bbox_to_anchor=(.5,.036),frameon=False,fontsize=9)
    fig.text(.5,.01,'All descendants shown: divided arms have 32 cells at 100 and 64 at 200. Colors are measured origins; naive stars are controls, not extra preparations.',ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.12,1,.95));save(fig,output,'fresh-identity-context',notes)

    rows=result['rows']
    def row(ci,context,count):
        matches=[r for r in rows if r['source_clock']==ci and r['solver']==g['primary_solver'] and r['context']==context and r['count']==count]
        if len(matches)!=1:raise ValueError('Exactly one qualified summary row per source/input/count required')
        return matches[0]
    fig,axes=plt.subplots(3,2,figsize=(13,13.5));ax=axes[0,0]
    source_formed=retained[:,0];pair=(stable==0).sum(-1)>=2;pair&=(stable==1).sum(-1)>=2
    strong=np.asarray(result['strong_flags'],bool)[:,mi]
    stages=[source_formed,source_formed&pair,strong];stage_names=['Opposing\nformation','Formation +\nstable origin pairs','Full registered\nconjunction']
    notes['unconditional_counts']={}
    for j,flags in enumerate(stages):
        vals=[int(flags[ci].sum()) for ci in range(2)]+[int(flags.all(0).sum())]
        ax.bar(j+np.array([-.24,0,.24]),vals,width=.22,color=['#95bace','#d5e3eb','#285574'],edgecolor='#285574',lw=.6)
        notes['unconditional_counts'][stage_names[j].replace('\n',' ')]=dict(source_counts=vals[:2],both_sources=vals[2])
    ax.axhline(6,color='black',lw=.8,ls='--')
    ax.set(xticks=range(3),xticklabels=stage_names,ylim=(0,P+1),yticks=[0,6,12,18,24],ylabel='Preparations out of all 24',title='A  Unconditional evidence; dashed full-criterion floor')
    ax.grid(axis='y',alpha=.15)
    ax=axes[0,1];source_counts=[]
    for ci in range(2):
        values=[int((stable[ci]==0).sum()),int((stable[ci]==1).sum()),int((stable[ci]<0).sum())];source_counts.append(values);bottom=0
        for amount,color in zip(values,[BAND_COLORS[0],BAND_COLORS[1],'#9ca5aa']):
            ax.bar(ci,amount,bottom=bottom,color=color,width=.65);bottom+=amount
    notes['source_mother_counts_N_G_not_stable_strict']=source_counts
    ax.set(xticks=[0,1],xticklabels=[f'h={dt:g}' for dt in clocks],ylim=(0,P*n),ylabel='Source mothers; nested within 24 preparations',title='B  Which origins enter conditional memory fractions?')
    ax.legend(handles=[Patch(color=c,label=l) for c,l in zip([BAND_COLORS[0],BAND_COLORS[1],'#9ca5aa'],['Stable N','Stable G','Other / not stable strict'])],frameon=False,fontsize=8)
    groups=[(context,count) for context in g['contexts'] for count in g['counts']]
    group_names=[f'{context}\n'+('fixed 16' if count=='undivided' else '16→64') for context,count in groups]
    for ax,flag,letter,title in [(axes[1,0],'inheritance','C','Inherited maternal profile; every descendant'),
                                (axes[1,1],'return_to_common','D','Return to matched common-input state')]:
        for ci in range(2):
            for profile in ['G','N']:
                fractions=[]
                for context,count in groups:
                    rr=row(ci,context,count);den=rr[profile+'_stable_source_origins'];num=rr[profile+'_'+flag+'_count']
                    fractions.append(num/den if den else np.nan)
                ax.plot(np.arange(6)+(ci-.5)*.07,fractions,color=PROFILE_COLORS[profile],
                    marker=MARKERS[ci],ls='-' if ci==0 else '--',ms=4,lw=.85,
                    markerfacecolor=PROFILE_COLORS[profile] if ci==0 else 'white')
        ax.set(xticks=range(6),xticklabels=group_names,ylim=(-.03,1.03),ylabel='Fraction of measured stable source origins',title=f'{letter}  {title}')
        ax.grid(axis='y',alpha=.15)
    ax=axes[2,0]
    for ci in range(2):
        for j,(context,count,profile) in enumerate([('low','undivided','G'),('low','divided','G'),('high','undivided','N'),('high','divided','N')]):
            rr=row(ci,context,count);den=rr[profile+'_stable_source_origins'];num=rr[profile+'_effective_displacement_count']
            ax.scatter(j+(ci-.5)*.09,num/den if den else np.nan,marker=MARKERS[ci],s=35,
                facecolors=PROFILE_COLORS[profile] if ci==0 else 'none',edgecolors=PROFILE_COLORS[profile],lw=.8)
    ax.set(xticks=range(4),xticklabels=['G at low\nfixed 16','G at low\n16→64','N at high\nfixed 16','N at high\n16→64'],ylim=(-.03,1.03),
        ylabel='Stable source origins with every descendant resolved',title='E  Was each adverse challenge effective?')
    ax.grid(axis='y',alpha=.15)
    ax=axes[2,1]
    for ci in range(2):
        for j,(context,count) in enumerate(groups):
            records=[result['readouts'][f'c{ci}-{pi:02d}-{context}-{count}-{g["primary_solver"]}'] for pi in range(P)]
            for code,profile in [(1,'G'),(0,'N')]:
                values=[value for rec in records for source_code,value in zip(rec['source_codes'],rec['min_marker_production_ratio']) if source_code==code and value is not None]
                values=np.asarray(values,float);jitter=np.linspace(-.035,.035,len(values))
                ax.scatter(j+jitter+(ci-.5)*.10+(.10 if code==1 else -.10),values,marker=MARKERS[ci],s=8,
                    facecolors=PROFILE_COLORS[profile] if ci==0 else 'none',edgecolors=PROFILE_COLORS[profile],lw=.4,alpha=.4)
    ax.axhline(cfg['garden_limits']['new_production_ratio'],color='black',ls='--',lw=.8)
    ax.set(xticks=range(6),xticklabels=group_names,yscale='log',ylabel='Least daughter dominant-marker new production\n/ allocated transfer-origin amount',title='F  Regeneration; all stable origins shown')
    ax.grid(axis='y',alpha=.15)
    fig.suptitle('Separate whole-preparation evidence from conditional lineage behavior',fontsize=15)
    legend=[Patch(color=color,label=label) for color,label in zip(['#95bace','#d5e3eb','#285574'],[f'Source h={clocks[0]:g}',f'Source h={clocks[1]:g}','Both sources'])]
    legend+=[Line2D([],[],color=PROFILE_COLORS[profile],marker='o',ls='none',label=profile+' source origin') for profile in ['G','N']]
    fig.legend(handles=legend,loc='lower center',ncol=5,bbox_to_anchor=(.5,.032),frameon=False,fontsize=9)
    fig.text(.5,.011,'Conditional fractions use measured stable strict origins; cells are not independent replicates. 16→64 denotes two divisions; cue efficacy at 100 uses 32 descendants.',ha='center',fontsize=9)
    fig.text(.5,.001,'Positive state-choice memory remains conditional on supplied receptor input; no closed-cell self-sufficiency, biological lineage or zygote development is established.',ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.08,1,.96));save(fig,output,'fresh-identity-inheritance',notes)
    notes['strong_criterion_source_counts']=[int(a.sum()) for a in strong]
    notes['strong_criterion_both_source_count']=int(strong.all(0).sum())
    return notes


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=Path);parser.add_argument('--output',type=Path)
    args=parser.parse_args();cfg,result,initial,case_reader=read(args.root);output=args.output or args.root
    notes=plots(cfg,result,initial,output,case_reader)
    notes['input_hashes']={name:hashlib.sha256((args.root/name).read_bytes()).hexdigest()
        for name in ['registration.json','result.json','independent_audit.json','initial.npz']}
    notes['plotter_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    (output/'figure_notes.json').write_text(json.dumps(notes,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(figures=notes['figures'],strongest_both_source_count=notes['strong_criterion_both_source_count'])))


if __name__=='__main__':main()
