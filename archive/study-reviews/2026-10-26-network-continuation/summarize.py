import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/network-continuation')
OUT=Path(__file__).parent
summary=json.loads((ROOT/'summary.json').read_text())
records=[json.loads((Path(r['folder'])/'result.json').read_text()) for r in summary['results']]
fine=[r for r in records if r['job']['level']=='fine' and r['step']==.02]
report=dict(production_seconds=summary['seconds'],families=[])
for r in fine:
    report['families'].append(dict(history=r['job']['history'],branch=r['job']['branch'],start=r['start_name'],slice=r['settings']['name'],
                                   folds=[e['parameter'] for e in r['events']],
                                   uniform_crossings=[v['parameter'] for v in r['uniform']['crossings']],
                                   anchors=[{k:v for k,v in a.items() if k!='state'} for a in r['anchors']]))
(OUT/'science-summary.json').write_text(json.dumps(report,indent=2)+'\n')

fig,axes=plt.subplots(2,3,figsize=(12,7),sharey=True)
colors={'untouched':'#23698d','exact':'#cf6b31'}
for col,history in enumerate([1101,1102,1103]):
    for row,slice_name in enumerate(['basal','withdrawal']):
        ax=axes[row,col]
        for start,color in colors.items():
            r=next(r for r in fine if r['job']['history']==history and r['job']['branch']=='polarity' and r['start_name']==start and r['settings']['name']==slice_name)
            data=r['rows'];event=r['events'][0];index=event['index']
            # Include the independently refined fold as the common endpoint of
            # the stable and unstable portions, rather than joining across it.
            left=data[:index]+[event];right=[event]+data[index:]
            ax.plot([p['parameter'] for p in left],[p['log_contrast'] for p in left],color=color,lw=2,label='Inherited' if start=='untouched' else 'Exchanged')
            ax.plot([p['parameter'] for p in right],[p['log_contrast'] for p in right],color=color,lw=1.5,ls='--')
            ax.plot(event['parameter'],event['log_contrast'],'o',color=color,ms=5)
        ax.axhline(0,color='#555555',lw=1,label='Uniform (stable here)')
        if row==0:
            ax.set_title(f'History {history}');ax.set_xlabel('Basal production, rho');ax.set_xlim(0,.085)
        else:
            ax.set_xscale('log');ax.set_xlim(.009,1);ax.set_xlabel('Network-wide coupling, s')
            ax.axvline(.01,color='#555555',ls=':',lw=1)
        ax.grid(alpha=.15)
axes[0,0].legend(frameon=False,fontsize=9)
for ax in axes[:,0]:ax.set_ylabel('Chemical contrast: SD(log activator)')
fig.suptitle('Full-network pattern branches have finite stability limits',fontsize=14)
fig.text(.5,.015,'Polarity-context endpoint graphs; all 16 cells free. Solid: stable branch; dashed: unstable branch; dot: fold.\nTop: full coupling. Bottom: rho = 0.001. Uniform stability checked separately; other attractors are not excluded.',ha='center',fontsize=9)
fig.tight_layout(rect=(0,.075,1,.95))
fig.savefig(OUT/'full-network-branches.png',dpi=180)
fig.savefig(OUT/'full-network-branches.pdf')

review=json.loads((ROOT/'review/review.json').read_text())
from matplotlib.colors import ListedColormap
fig,axes=plt.subplots(1,2,figsize=(9,6),sharey=True)
branches=['off','tension_adhesion','polarity','full'];starts=['untouched','exact','uniform']
labels=[f"{h} / {b.replace('_',' + ')}" for h in [1101,1102,1103] for b in branches]
for ax,slice_name,title in zip(axes,['basal','withdrawal'],['Basal production 0.01; coupling 1','Basal production 0.001; coupling 0.01']):
    values=np.empty((12,3))
    for i,(h,b) in enumerate((h,b) for h in [1101,1102,1103] for b in branches):
        for j,start in enumerate(starts):
            r=next(r for r in review['dynamics'] if r['history']==h and r['branch']==b and r['slice']==slice_name and r['start']==start)
            values[i,j]={'uniform':0,'pattern':1}[r['outcome']]
    ax.imshow(values,cmap=ListedColormap(['#dce8ef','#df854f']),vmin=0,vmax=1,aspect='auto')
    for i in range(12):
        for j in range(3):ax.text(j,i,'Pattern' if values[i,j] else 'Uniform',ha='center',va='center',fontsize=9)
    ax.set_xticks(range(3),['Inherited','Exchanged','Near uniform'])
    ax.set_title(title,fontsize=11)
    ax.set_yticks(range(12),labels)
    for border in [3.5,7.5]:ax.axhline(border,color='white',lw=3)
fig.suptitle('A lost pattern branch can be replaced by another stable pattern',fontsize=13)
fig.text(.5,.015,'Refined endpoint graphs; independent Radau/BDF trajectories through 960 units.\nThree alternative withdrawal patterns are separately checked across source clocks and ±1% perturbations.',ha='center',fontsize=9)
fig.tight_layout(rect=(0,.065,1,.94))
fig.savefig(OUT/'full-network-outcomes.png',dpi=180)
fig.savefig(OUT/'full-network-outcomes.pdf')
