"""Plot all primary control patches and the two matched sides."""
import csv
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
P=Path(__file__).resolve().parent
j=json.loads((P/"results.json").read_text())
target=lambda r:(float(r['fluid_threshold'])==1.8 and float(r['cortex_threshold'])==2 and r['registration']=='follow' and r['grid']=='primary')
data=[r for r in j['intervals'] if target(r)]
with (P/'regions.csv').open() as f: rows=[r for r in csv.DictReader(f) if target(r)]
time=lambda t:sorted((r for r in rows if float(r['t_h'])==t),key=lambda r:int(r['region']))
a,b=time(3),time(4)
dirs=np.array([[float(r['dir_'+k]) for k in 'zyx'] for r in a])
ang=np.rad2deg(np.arccos(np.clip(dirs@dirs[0],-1,1)))
delta=np.array([float(r['rho_um'])-float(s['rho_um']) for r,s in zip(a,b)])
fig,(left,right)=plt.subplots(1,2,figsize=(9,3.9),layout='constrained',width_ratios=[.90,1.4])
dates=['3–3.5 h','3.5–4 h','3–4 h']
colors=['#096b65','#c26234','#687687']
for step,(nm,label) in enumerate(zip(['cavity','opposite','reference_median'],['Above cavity','Opposite','Regional median'])):
    left.bar(np.arange(3)+(step-1)*.23,[r['um'][nm] for r in data],width=.215,color=colors[step],label=label)
left.set_xticks(range(3),dates);left.legend(frameon=False,fontsize=8)
left.set_title('When the cortex moved')
right.scatter(ang[2:],delta[2:],s=22,color='#657895',alpha=.8,label='Reference patches',linewidths=0)
for i in (0,1): right.scatter(ang[i],delta[i],marker='D',s=52,color=colors[i],zorder=4)
right.axhline(np.median(delta[2:]),color='#687687',lw=1,ls=':',label='Reference median')
right.set(xticks=[0,45,90,135,180],xlabel='Angle from cavity at hour 3 (degrees)',title='Where the cortex moved, hours 3–4')
right.legend(frameon=False,fontsize=8,loc='lower left')
for ax in (left,right):
    ax.axhline(0,color='#34424f',lw=.8)
    ax.spines[['top','right']].set_visible(False)
left.set_ylabel('Radial change (µm, inward positive)')
fig.savefig(P/'regional_motion.png',dpi=165)
