from pathlib import Path
import json,hashlib
import numpy as np
from scipy.integrate import trapezoid
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
O=Path(__file__).parent;B=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies');out=[]
fig,axes=plt.subplots(1,3,figsize=(11,3.9),sharey=True)
for ax,seed in zip(axes,[1101,1102,1103]):
 for context,color in [('low','#2478b5'),('high','#c15a25')]:
  points=[]
  for age,root in [(18,B/'development-response-timing/t18'),(78,B/'development-response-timing/t78'),(258,B/'native-development-response')]:
   records=json.loads((root/f'h{seed}-{context}-responses.json').read_text());short=[r['distances']['refined'] for r in records if r['window']==6];points.append(np.mean(short))
   low,high=min(short),max(short)
   ax.vlines(age,low,high,color=color,lw=3)
   for sign,marker in [('minus','v'),('plus','^')]:
    rec=next(r for r in records if r['window']==6 and r['label']==sign);ax.scatter(age,rec['distances']['refined'],color=color,marker=marker,s=40)
   controls={};waves={};tt=None
   for state in ['low','high']:
    key=f'h{seed}_{context}_{state}';c=root/(key+'_control_refined');ch=json.loads((c/'history.json').read_text());job=json.loads((c/'result.json').read_text())['job'];cell=job['cell'];cu=np.array([x['chemistry'] for x in ch]);cv=np.array([x['volumes'][cell] for x in ch]);controls[state]=dict(initial=cu[0,:,cell].tolist(),final=cu[-1,:,cell].tolist())
    for sign in ['minus','plus']:
     d=root/(key+'_'+sign+'_refined');h=json.loads((d/'history.json').read_text());u=np.array([x['chemistry'] for x in h]);v=np.array([x['volumes'][cell] for x in h]);tt=np.array([x['time']-age for x in h]);waves[state,sign]=(u[:,:,cell]*v[:,None]-cu[:,:,cell]*cv[:,None])/job['dose']
   late={}
   for sign in ['minus','plus']:
    e=waves['high',sign]-waves['low',sign];mask=tt>=6-1e-10;late[sign]=float(np.sqrt(trapezoid(np.mean(e[mask]**2,axis=1),tt[mask])/(tt[-1]-tt[mask][0])))
    # Recompute primary/secondary readouts without the study's assessment code.
    for window in [6,24]:
     m=tt<=window+1e-10;value=float(np.sqrt(trapezoid(np.mean(e[m]**2,axis=1),tt[m])/(tt[m][-1]-tt[m][0])))
     expected=next(r['distances']['refined'] for r in records if r['window']==window and r['label']==sign)
     if not np.isclose(value,expected,rtol=1e-10,atol=1e-12):raise ValueError('Independent response mismatch')
   out.append(dict(history=seed,age=age,recipient_context=context,primary_range=[low,high],controls=controls,late_6_24_rms=late))
  ax.plot([18,78,258],points,color=color,alpha=.7,label=f'{context.capitalize()} recipient')
 ax.axhline(.01,color='gray',ls='--',lw=1);ax.set_yscale('log');ax.set_xticks([18,78,258]);ax.set_xlabel('Age at challenge (model units)');ax.set_title(f'History {seed}');ax.grid(axis='y',alpha=.2)
axes[0].set_ylabel('State-effect RMS, first 6 units');axes[0].legend(fontsize=8)
fig.suptitle('Early responses distinguish native states more strongly at later sampled ages',fontsize=12)
fig.text(.5,.015,'Triangles: negative / positive equal-amount challenges. Dashed line: 0.01 detection floor. Three existing histories; retrospective cell selection.',ha='center',fontsize=8)
fig.tight_layout(rect=[0,.07,1,.95]);fig.savefig(O/'developmental-response-timing.png',dpi=180)
(O/'diagnostics.json').write_text(json.dumps(out,indent=2)+'\n')
for x in out:print(x['history'],x['age'],x['recipient_context'],'early',x['primary_range'],'late',x['late_6_24_rms'],flush=True)
