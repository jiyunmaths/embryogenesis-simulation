from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
HERE=Path(__file__).resolve().parent;ROOT=Path('archive/study-runs/2026-10-14-fresh-withdrawal-rate')
s=json.loads((ROOT/'summary.json').read_text());rows=[r for r in s['results'] if r['job']['level']=='fine'];data=[]
for r in rows:data.append([0 if t['outcome']=='low' else 1 for t in r['trials'] if t['start_branch']=='low'])
fig,ax=plt.subplots(figsize=(11,4.5));ax.imshow(data,cmap=ListedColormap(['#2563eb','#d97706']),vmin=0,vmax=1,aspect='auto')
for i in range(3):
 for j in range(6):ax.text(j,i,'Low retained' if data[i][j]==0 else 'Switched high',ha='center',va='center',color='white',fontsize=10)
ax.set_yticks([0,1,2],[f"History {r['job']['seed']}" for r in rows]);ax.set_xticks(range(6),['Immediate','Ramp: 1','Ramp: 10','Ramp: 100','Ramp: 1,000','Wait 1,000,\nthen immediate']);ax.set_xlabel('Schedule duration in model units; all end at 1% coupling')
ax.set_title('Gradual withdrawal preserves the low state where abrupt withdrawal loses it',pad=15)
fig.tight_layout(rect=[0,.18,1,1]);fig.text(.5,.035,'Preselected untouched-polarity context in each history; finer source clock shown, both clocks agree.\nAll schedules have 960 post-withdrawal units. High-state controls remain high. Neighbors remain clamped.',ha='center',fontsize=9)
fig.savefig(HERE/'withdrawal-rate.png',dpi=170);fig.savefig(HERE/'withdrawal-rate.svg')
