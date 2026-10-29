"""Compact result figure; histories, not cells, are the reporting rows."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

root=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/regulatory-comparator')
s=json.loads((root/'summary.json').read_text())
histories=[1101,1102,1103];columns=[('contact','early'),('contact','mature'),('global','early'),('global','mature')]
scores=np.zeros((3,4));annotations=np.empty((3,4),object);records=[]
for i,h in enumerate(histories):
    for j,(mode,stage) in enumerate(columns):
        family=next(f for f in s['results'] if f['history']==h and f['mode']==mode)
        rows=[r for r in family['cases'] if r['clock']=='fine' and r['stage']==stage and r['pair_class'] in ['high','low']]
        qualified=[r for r in rows if r['numerical_gate']['passed']]
        improved=sum(r['outcomes']['Radau']['0.2:0.8']['classification'] in ['restored','partially_improved'] for r in qualified)
        unsettled=sum(r['outcomes']['Radau']['0.2:0.8']['classification']=='unresolved' for r in qualified)
        scores[i,j]=improved/len(qualified)
        annotations[i,j]=f'{improved}/{len(qualified)}'+('*' if len(qualified)<len(rows) else '')+('†' if unsettled else '')
        records.append(dict(history=h,mode=mode,stage=stage,improved=improved,qualified=len(qualified),
                            excluded=len(rows)-len(qualified),unsettled=unsettled))

plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig,axes=plt.subplots(1,2,figsize=(12,4.5),gridspec_kw={'width_ratios':[1,1.35]})
with np.load(root/'h1102_global/formation_fine.npz') as z:
    y=z['Radau'];t=z['times']
    roles=np.array(json.loads((root/'h1102_global/mature/selection.json').read_text())['labels'])==1
    for i in range(16):axes[0].plot(t,np.log10(y[:,i]/y[:,16+i]),color='#3274a1' if roles[i] else '#d88432',alpha=.55,lw=1.2)
axes[0].axvline(5,color='#333333',ls='--',lw=1)
axes[0].text(5.25,-2.6,'Early intervention',fontsize=9)
axes[0].set(xlim=(0,15),xlabel='Model time',ylabel='log₁₀(N / G)',title='A  Regulatory profiles separate')
axes[0].text(.03,.96,'History 1102 · global reception',transform=axes[0].transAxes,va='top',fontsize=9,
             bbox=dict(facecolor='white',edgecolor='none',alpha=.85,pad=2))
im=axes[1].imshow(scores,vmin=0,vmax=1,cmap='Blues',aspect='auto')
axes[1].set_xticks(range(4),['Contact\nearly','Contact\nmature','Global\nearly','Global\nmature'])
axes[1].set_yticks(range(3),[f'History {h}' for h in histories])
axes[1].set_title('B  Composition improves in selected perturbations')
for i in range(3):
    for j in range(4):axes[1].text(j,i,annotations[i,j],ha='center',va='center',color='white' if scores[i,j]>.6 else '#172a3a',fontsize=12)
fig.colorbar(im,ax=axes[1],label='Fraction of qualified cases with improvement',fraction=.04,pad=.03)
fig.text(.06,.035,'Counts are nested perturbations, not independent embryos. * One numerical exclusion. † One unsettled case included in denominator.',fontsize=9)
fig.tight_layout(rect=(0,.08,1,1))
out=Path('docs/images');out.mkdir(exist_ok=True)
fig.savefig(out/'regulatory-comparator.png',dpi=180)
fig.savefig(out/'regulatory-comparator.svg')
(out/'regulatory-comparator.json').write_text(json.dumps(records,indent=2)+'\n')
print(json.dumps(records,indent=2))
