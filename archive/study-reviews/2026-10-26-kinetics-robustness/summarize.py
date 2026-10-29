"""Compact scientific synthesis; raw evidence remains under the registered root."""
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/kinetics-robustness')
OUT=Path(__file__).parent
summary=json.loads((ROOT/'summary.json').read_text())
records=[json.loads((Path(i['folder'])/'result.json').read_text()) for i in summary['results']]
fine=[r for r in records if r['metadata']['level']=='fine']
config=json.loads((ROOT/'protocol.json').read_text())['config']
rows=[];selected=[]
for variant in config['variants']:
    rs=[r for r in fine if r['variant']==variant]
    folds=[f['scale'] for r in rs for f in r['folds']]
    groups={}
    for h in [1101,1102,1103]:
        subset=[r for r in rs if r['metadata']['history']==h]
        groups[str(h)]=dict(contexts=len(subset),distinct_crossed=sum(r['crossed_log_separation']>.1 and all(t['outcome']!='unresolved' for t in r['trials'][:2]) for r in subset),
                            two_stable_full=sum(sum(x['stable'] for x in r['scan'][-1]['roots'])==2 for r in subset),folds=sum(bool(r['folds']) for r in subset))
    rows.append(dict(**variant,contexts=len(rs),histories=groups,
                     two_stable_full=sum(sum(x['stable'] for x in r['scan'][-1]['roots'])==2 for r in rs),
                     distinct_crossed=sum(r['crossed_log_separation']>.1 and all(t['outcome']!='unresolved' for t in r['trials'][:2]) for r in rs),
                     converged_crossed=sum(r['crossed_log_separation']<=1e-4 and all(t['outcome']!='unresolved' for t in r['trials'][:2]) for r in rs),
                     unresolved_crossed=sum(any(t['outcome']=='unresolved' for t in r['trials'][:2]) for r in rs),
                     folds=sum(bool(r['folds']) for r in rs),fold_points=len(folds),
                     root_count_increases=sum(f['root_counts_below_above']==[1,3] for r in rs for f in r['folds']),
                     root_count_decreases=sum(f['root_counts_below_above']==[3,1] for r in rs for f in r['folds']),
                     fold_range=[min(folds),max(folds)] if folds else None))
    for r in rs:
        if r['metadata']['branch']=='polarity' and r['metadata']['arm']=='untouched' and r['metadata']['position']==0:
            selected.append(dict(history=r['metadata']['history'],**variant,
                                 folds=[f['scale'] for f in r['folds']],
                                 withdrawals=[{k:t[k] for k in ['schedule','duration','start_branch','outcome','endpoint']} for t in r['trials'] if t['assay']=='withdrawal']))
report=dict(variants=rows,selected_withdrawal_contexts=selected,production_seconds=summary['seconds'])
approximations=[]
for r in fine:
    if r['variant']['kappa']==0 and r['variant']['rho'] in [.0001,.001] and r['folds']:
        c=r['metadata']['context'];beta=r['metadata']['beta'];rho=r['variant']['rho']
        estimate=4*beta*rho/(c['inhibitor_input']-4*beta*c['activator_input'])
        actual=r['folds'][0]['scale']
        approximations.append(dict(key=r['metadata']['key'],rho=rho,estimate=estimate,actual=actual,relative_error=abs(estimate/actual-1)))
report['small_rho_fold_approximation']=approximations
(OUT/'science-summary.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(rows,indent=2))

# One comparable, preselected target per history, not a pooled cell sample.
fig,axes=plt.subplots(1,3,figsize=(12,4.2),sharex=True,sharey=True)
colors={0.:'#3f566c',.0001:'#159d91',.001:'#d17719',.01:'#a63b5a'}
for ax,h in zip(axes,[1101,1102,1103]):
    for rho,color in colors.items():
        r=next(r for r in fine if r['metadata']['history']==h and r['metadata']['branch']=='polarity' and r['metadata']['arm']=='untouched' and r['metadata']['position']==0 and r['variant']==dict(rho=rho,kappa=0.))
        # Plot the low branch only while three roots exist. Its middle saddle
        # branch is dotted; isolated single states must never masquerade as low.
        low=[(s['scale'],s['roots'][0]['state'][0]) for s in r['scan'] if s['scale']>0 and len(s['roots'])==3]
        saddle=[(s['scale'],s['roots'][1]['state'][0]) for s in r['scan'] if s['scale']>0 and len(s['roots'])==3]
        for fold in r['folds']:
            low.append((fold['scale'],fold['state'][0]))
            saddle.append((fold['scale'],fold['state'][0]))
        low.sort();saddle.sort()
        if low:ax.loglog(*np.array(low).T,color=color,label=fr'$\rho={rho:g}$',lw=2)
        if saddle:ax.loglog(*np.array(saddle).T,color=color,ls=':',alpha=.7,lw=1)
        for fold in r['folds']:
            ax.plot(fold['scale'],fold['state'][0],'o',color=color,ms=5)
    ax.axvline(.01,color='#333333',ls='--',lw=1)
    ax.set_title(f'History {h}');ax.set_xlabel('Remaining coupling, s')
    ax.set_xlim(1e-5,1);ax.set_ylim(1e-9,.5);ax.grid(alpha=.16,which='major')
axes[0].set_ylabel('Equilibrium activator, a')
axes[0].legend(frameon=False,fontsize=9,loc='upper left')
fig.suptitle('Basal production terminates the low branch before complete withdrawal',fontsize=13)
fig.text(.5,.015,'Solid: stable low branch   ··· unstable intermediate branch   ● fold   -- withdrawal endpoint (s = 0.01)\nNo saturation; held neighbors; selected fresh-history target; high branch omitted for clarity.',ha='center',fontsize=9)
fig.tight_layout(rect=(0,.1,1,.93))
fig.savefig(OUT/'kinetics-low-branch.png',dpi=180)
fig.savefig(OUT/'kinetics-low-branch.pdf')
