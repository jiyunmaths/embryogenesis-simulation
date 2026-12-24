"""Independent exact-subdivision and restricted finite-friction flow audit."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu
from benchmarks.rim_young_independent_audit import calc
from benchmarks.rim_line_friction_moving_independent_audit import fields
from embryo.vertex_doublet import triangle_areas_gradients

PREV=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-line-friction-moving-v2')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def key(face):
 a,b,c=map(int,face);return min((a,b,c),(b,c,a),(c,a,b))
def refinement(x,y,coarse,fine):
 n=len(x);all_edges=set()
 for faces in coarse:
  for f in faces:
   for i,j in ((0,1),(1,2),(2,0)):all_edges.add(tuple(sorted((int(f[i]),int(f[j])))))
 lookup={tuple(point):i for i,point in enumerate(y[n:],start=n)};mapping={e:lookup[tuple((x[e[0]]+x[e[1]])/2)] for e in all_edges}
 good=len(mapping)==len(y)-n and len(set(mapping.values()))==len(mapping) and np.array_equal(x,y[:n]);r=list(range(n));c=list(range(n));vals=[1.]*n
 for (i,j),k in mapping.items():r.extend((k,k));c.extend((i,j));vals.extend((.5,.5))
 P=coo_matrix((vals,(r,c)),shape=(len(y),n)).tocsr();good &= np.max(np.abs(P@x-y))<=1e-13
 for old,new in zip(coarse,fine):
  expected=[]
  for a,b,c0 in old:
   ab=mapping[tuple(sorted((int(a),int(b))))];bc=mapping[tuple(sorted((int(b),int(c0))))];ca=mapping[tuple(sorted((int(c0),int(a))))]
   expected.extend(((a,ab,ca),(ab,b,bc),(ca,bc,c0),(ab,bc,ca)))
  good &= sorted(map(key,expected))==sorted(map(key,new))
 return P,bool(good)
def main():
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();path=a.root/'static.json';src=json.loads(path.read_text());checks={'pins':all(sha(p)==h for p,h in src['pins_before'].items())};rows={}
 for shape,row in src['static'].items():
  file=a.root/f'static_{shape}.npz'
  with np.load(file,allow_pickle=False) as z:v={k:z[k] for k in z.files}
  with np.load(PREV/f'{shape}_n16_dt1024.npz',allow_pickle=False) as z:old={k:z[k] for k in z.files}
  x=old['states'][0];y=v['vertices'];cc=[old['cell_faces_0'],old['cell_faces_1']];fc=[v['cell_faces_0'],v['cell_faces_1']];ii=old['interface_faces'];fi=v['interface_faces'];P,exact=refinement(x,y,cc+[ii],fc+[fi])
  ca=calc(x,cc,ii,1.2,.05);fa=calc(y,fc,fi,1.2,.05);c=fields(x,cc,ii,ca['gradient'],.2);f=fields(y,fc,fi,fa['gradient'],.2)
  errors={}
  for prefix,ref in [('coarse',c),('nested',f)]:
   for k in ('gradient','volume_gradients','velocity','constrained_force','multipliers','area_weights','line_weights','metric_weights','nodal_dissipation'):errors[prefix+'_'+k]=float(np.max(np.abs(v[prefix+'_'+k]-ref[k])))
  B=np.array([P.T@z for z in f['volume_gradients']]);g=P.T@f['gradient'];M=(P.T@diags(f['metric_weights'])@P).tocsc();solve=splu(M).solve;ig=solve(g);iv=np.array([solve(z) for z in B]);pressure=np.linalg.solve(np.einsum('kij,lij->kl',B,iv),np.einsum('kij,ij->k',B,ig));vr=-.05*solve(g-np.einsum('k,kij->ij',pressure,B));diss=float(-np.sum(g*vr));errors['restricted_velocity']=float(np.max(np.abs(v['restricted_velocity']-vr)));errors['restricted_multipliers']=float(np.max(np.abs(v['restricted_multipliers']-pressure)))
  area,grad=triangle_areas_gradients(y,fi);restricted_rate=float(np.sum(grad*(P@vr))/sum(area));free_rate=float(np.sum(grad*f['velocity'])/sum(area));area_c,gc=triangle_areas_gradients(x,ii);coarse_rate=float(np.sum(gc*c['velocity'])/sum(area_c));coarse_d=float(sum(c['nodal_dissipation']));fine_d=float(sum(f['nodal_dissipation']))
  pullg=float(np.linalg.norm(c['gradient']-P.T@f['gradient'])/max(np.linalg.norm(c['gradient']),1e-30));pullv=max(float(np.linalg.norm(g1-P.T@g2)/max(np.linalg.norm(g1),1e-30)) for g1,g2 in zip(c['volume_gradients'],f['volume_gradients']))
  valid=bool(sha(file)==row['arrays_sha'] and exact and max(errors.values())<=1e-9 and abs(ca['energy']-fa['energy'])<=1e-10 and np.allclose(ca['volumes'],fa['volumes'],rtol=1e-12,atol=1e-12) and pullg<=1e-10 and pullv<=1e-10 and abs(sum(c['metric_weights'])-sum(f['metric_weights']))<=1e-10 and abs(sum(c['line_weights'])-sum(f['line_weights']))<=1e-12 and coarse_d<=diss+1e-10 and diss<=fine_d+1e-10 and abs(restricted_rate-row['nested']['restricted_rate'])<=1e-10 and abs(free_rate-row['nested']['rate'])<=1e-10 and abs(coarse_rate-row['coarse']['rate'])<=1e-10)
  rows[shape]=dict(passed=valid,exact_refinement=exact,errors=errors,pullback_gradient=pullg,pullback_volume_gradients=pullv,coarse_dissipation=coarse_d,restricted_dissipation=diss,fine_dissipation=fine_d,coarse_rate=coarse_rate,restricted_rate=restricted_rate,fine_rate=free_rate);print(shape,'audit',valid,flush=True)
 checks['both_cases']=set(rows)=={'control','shape'} and all(v['passed'] for v in rows.values());checks['producer_static_gate']=bool(src['static_passed']);out=dict(passed=bool(all(checks.values())),producer_sha256=sha(path),audit_sha256=sha(__file__),checks=checks,cases=rows)
 with a.output.open('x') as f:json.dump(out,f,indent=2,allow_nan=False);f.write('\n')
 print(json.dumps(checks),flush=True)
if __name__=='__main__':main()
