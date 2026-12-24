"""Read-only independent audit of registered static force/metric outputs."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from benchmarks.rim_nested_independent_audit import areas,volume,sha

ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-force-metric-diagnostic-v1')

def load(name):
 with np.load(ROOT/(name+'.npz'),allow_pickle=False) as z:
  cells=[z[f'cell_{i}'].copy() for i in range(len([k for k in z.files if k.startswith('cell_')]))]
  return z['vertices'].copy(),cells,z['interface'].copy()

def build(x,c,inter):
 keys={tuple(sorted(t)) for t in inter.tolist()};free=[f[np.array([tuple(sorted(t)) not in keys for t in f.tolist()],bool)] for f in c]
 patch=[*free]+([inter] if len(inter) else []); gamma=[1.]*len(free)+([2.4] if len(inter) else []);m=np.zeros(len(x));g=np.zeros_like(x);E=0.
 for f,t in zip(patch,gamma):
  area,grad=areas(x,f);E+=t*area.sum();g+=t*grad;np.add.at(m,f.ravel(),np.repeat(area/3,3))
 vols,vg=zip(*(volume(x,f) for f in c));vg=np.asarray(vg);w=1/m
 gram=np.einsum('kij,lij,i->kl',vg,vg,w);load=np.einsum('kij,ij,i->k',vg,g,w);p=np.linalg.solve(gram,load);v=-.05*(g-np.einsum('k,kij->ij',p,vg))*w[:,None]
 return dict(x=x,faces=c,inter=inter,E=E,V=np.asarray(vols),g=g,vg=vg,m=m,v=v,p=p,rate=float(np.sum(m[:,None]*v*v)/.05))

def prolong(c,f):
 n=len(c['x']);fmap={tuple(np.round(p,12)):i for i,p in enumerate(f['x'])}
 if len(fmap)!=len(f['x']):raise ValueError('coordinate mapping is not unique')
 rows=[];cols=[];data=[]
 for i,p in enumerate(c['x']):rows.append(fmap[tuple(np.round(p,12))]);cols.append(i);data.append(1.)
 edges=np.unique(np.sort(np.concatenate([face[:,[0,1]] for face in c['faces']]+[face[:,[1,2]] for face in c['faces']]+[face[:,[2,0]] for face in c['faces']]),axis=1),axis=0)
 for a,b in edges:
  k=fmap[tuple(np.round((c['x'][a]+c['x'][b])/2,12))];rows.extend([k,k]);cols.extend([a,b]);data.extend([.5,.5])
 if len(set(rows))!=len(f['x']):raise ValueError('prolongation does not cover every refined vertex')
 return coo_matrix((data,(rows,cols)),shape=(len(f['x']),n)).tocsr()

def audit_pair(c,f,old):
 P=prolong(c,f); M=(P.T@diags(f['m'])@P).tocsc();factor=splu(M);g=P.T@f['g'];vg=np.asarray([P.T@v for v in f['vg']]);sg=factor.solve(g);sv=np.asarray([factor.solve(v) for v in vg]);press=np.linalg.solve(np.einsum('kij,lij->kl',vg,sv),np.einsum('kij,ij->k',vg,sg));v=-.05*(sg-np.einsum('k,kij->ij',press,sv)); pv=P@v; residual=f['v']-pv
 metric=lambda z:float(np.sum(f['m'][:,None]*z*z)/.05)
 return dict(geometry_max=float(abs(P@c['x']-f['x']).max()),gradient_max=float(abs(P.T@f['g']-c['g']).max()),volume_gradient_max=max(float(abs(P.T@f['vg'][k]-c['vg'][k]).max()) for k in range(len(vg))),mass_max=float(abs(P.T@f['m']-c['m']).max()),restricted_rate=metric(pv),reported_restricted_error=abs(metric(pv)-old['restricted_rate']),fine_complement_rate=metric(residual),orthogonality=float(np.sum(f['m'][:,None]*pv*residual)/.05),restricted_constraint_max=float(abs(np.einsum('kij,ij->k',f['vg'],pv)).max()),original_coarse_rate=c['rate'],fine_rate=f['rate'],inequality=bool(c['rate']<=metric(pv)+1e-12 and metric(pv)<=f['rate']+1e-12))

def fd(a):
 rng=np.random.default_rng(20261115);d=rng.normal(size=a['x'].shape);d/=np.linalg.norm(d);h=1e-6
 plus=build(a['x']+h*d,a['faces'],a['inter']);minus=build(a['x']-h*d,a['faces'],a['inter'])
 obs=np.r_[(plus['E']-minus['E'])/(2*h),(plus['V']-minus['V'])/(2*h)];pred=np.r_[np.sum(a['g']*d),np.einsum('kij,ij->k',a['vg'],d)]
 return dict(independent_error=float(np.linalg.norm(pred-obs)/max(np.linalg.norm(obs),np.linalg.norm(pred),1e-30)),independent_pred=pred.tolist(),independent_obs=obs.tolist())

def run():
 producer=ROOT/'result.json'; report=json.loads(producer.read_text());pins={p:sha(p)==h for p,h in report['pins'].items()};pins.update({str(ROOT/(k+'.npz')):sha(ROOT/(k+'.npz'))==h for k,h in report['arrays'].items()})
 allmesh={k:build(*load(k)) for k in report['arrays']}; comparisons={}
 for k,a in allmesh.items():
  old=report['cases']['doublet']['coarse' if k=='doublet_coarse' else 'fine'] if k.startswith('doublet') else report['cases'][k.split('_')[0]]['levels'][int(k.split('_')[1])]
  comparisons[k]=dict(rate_error=float(abs(a['rate']-old['rate'])),energy_error=float(abs(a['E']-old['energy'])),volume_error=float(np.max(abs(a['V']-old['volumes']))),maxspeed_error=float(abs(np.linalg.norm(a['v'],axis=1).max()-old['max_speed'])),pressure_error=float(np.max(abs(a['p']-old['pressures']))),constraint_max=float(abs(np.einsum('kij,ij->k',a['vg'],a['v'])).max()))
 pairs={'doublet':audit_pair(allmesh['doublet_coarse'],allmesh['doublet_fine'],report['cases']['doublet'])}
 for j in range(3):pairs[f'faceted_{j}_{j+1}']=audit_pair(allmesh[f'faceted_{j}'],allmesh[f'faceted_{j+1}'],report['cases']['faceted']['exact_pairs'][j])
 diffs={name:fd(allmesh[key]) for name,key in [('doublet_coarse','doublet_coarse'),('doublet_fine','doublet_fine'),('faceted','faceted_0'),('smooth','smooth_0')]}
 smooth=[]
 for j in range(4):
  a=allmesh[f'smooth_{j}']; ell=np.sum((a['x']/np.array([1.,1.25,.8]))**2,axis=1); smooth.append(dict(rate=a['rate'],ellipsoid_constraint_max=float(np.max(abs(ell-1))),volume=a['V'].tolist(),energy=a['E']))
 rates=[v['rate'] for v in smooth];changes=[abs(rates[i+1]-rates[i]) for i in range(3)]
 valid=all(pins.values()) and all(max(v.values())<1e-9 for v in comparisons.values()) and all(v['inequality'] and max(v[k] for k in ['geometry_max','gradient_max','volume_gradient_max','mass_max','reported_restricted_error','restricted_constraint_max'])<1e-9 and abs(v['orthogonality'])<1e-9 for v in pairs.values()) and all(v['ellipsoid_constraint_max']<1e-12 for v in smooth)
 return dict(scope='independent verification of registered static diagnostic; does not overwrite failed original derivative gate',producer_sha256=sha(producer),self_sha256=sha(__file__),source_and_fixture_pins=pins,mesh_comparisons=comparisons,exact_pairs=pairs,independent_directional_derivatives=diffs,producer_directional_derivative_gate=report['derivative_gate'],producer_derivative_errors={k:v['relative_error'] for k,v in report['derivative_checks'].items()},smooth_geometry_levels=smooth,smooth_changes=changes,smooth_final_change_smaller=changes[-1]<changes[-2],passed_audit=bool(valid))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();r=run()
 with open(a.output,'x') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
 print(json.dumps(r,indent=2,allow_nan=False))
