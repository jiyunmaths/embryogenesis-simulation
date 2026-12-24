"""Read-only reconstruction of centroid-remesh-release-v1 saved outputs.

This checks saved arrays, parent prefixes, source pins and recorded remesh
events. It is not an independent trajectory replay or continuous-time proof.
"""
from pathlib import Path
import json,hashlib,numpy as np
root=Path(__file__).resolve().parents[1]
base=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
out=base/'centroid-remesh-release-v1'
pins=json.loads((out/'registration_pins.json').read_text())
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
miss=[]
for p,h in pins.items():
 q=root/p if not Path(p).is_absolute() else Path(p)
 if not q.exists() or sha(q)!=h:miss.append(p)
print('pins',len(pins),'bad',miss)
for F,ds in [(1,[512,1024]),(2,[512,1024]),(4,[512,1024]),(12,[1024,2048]),(24,[1024,2048])]:
 prev=None
 for den in ds:
  p=out/f'F{F}'/f'F{F}_dt{den}'; z=np.load(str(p)+'.npz'); j=json.loads(Path(str(p)+'.json').read_text()); m=json.loads(Path(str(p)+'_remesh.json').read_text()); ev=m['events']; good=[r for r in ev if r['applied']]; first=good[0]['time'] if good else float('inf')
  parent=base/(f'centroid-small-load-v1/F{F}/F{F}_dt{den}.npz' if F<=4 else f'centroid-load-release-v1/F{F}_dt{den}.npz'); ref=np.load(parent)
  # Saved parent trajectories are logged on every time step. Match times through first remap and the physical readouts; index align to exact times.
  ix=np.searchsorted(ref['time'],z['time'],side='left'); valid=(z['time']<first-1e-12)&(ix<len(ref['time'])); iz=np.flatnonzero(valid); ir=ix[valid]; aligned=np.max(np.abs(z['time'][iz]-ref['time'][ir])) if len(iz) else 0
  cols=['reaction','energy','work','dissipation','area']; prefix=max((np.max(np.abs(z[k][iz]-ref[k][ir])) for k in cols), default=0) if len(iz) else 0
  result_sha=j['npz_sha256']==sha(Path(str(p)+'.npz'))
  near={round(t['time'],12):t for t in j['triage']}
  during=[e for e in good if round(e['time'],12) in near]; crossing=[t for t in j['triage'] if t['outcome']=='numerical_bracket']
  # recompute recorded budget rather than use summary maximum
  budget=z['energy']-z['energy'][0]-z['work']+z['dissipation']; jump=(max((abs(e['energy_jump']) for e in good),default=0),max((abs(e['load_jump']) for e in good),default=0),max((e['volume_relative_jump'] for e in good),default=0),sum(e['inverted'] for e in good)); reactionjump=max((abs(e['reaction_after']-e['reaction_before']) for e in good),default=0)
  print(F,den,'sha',result_sha,'stop',j['issue'],'t',z['time'][-1],'release',j['released'],'bracket',crossing[0].get('bracket') if crossing else None,'minRbond',np.min(z['reaction'][z['bonded']]),'Rend',z['reaction'][-1],'area_min',min(z['area'][z['bonded']]),'first_remap',first,'nremap',len(good),'during-near',len(during),'first-during',during[0]['time'] if during else None,'budget',np.max(abs(budget)),'budgetlogdiff',np.max(abs(budget-z['budget'])),'vol',max(z['volume_error']),'kkt',max(max(z['kkt']),max(z['tangent'])),'quality',min(z['quality']),'interface',min(z['interface_quality']),'jumps',jump,'reactionjump',reactionjump,'prefix',len(iz),aligned,prefix,'embedfails',sum(e.get('embedded') is False for e in j['snapshots']))
