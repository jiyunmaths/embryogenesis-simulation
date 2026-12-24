"""Check fixed-input fold descriptive readout independently from sampled saved states."""
import json,sys,hashlib
from pathlib import Path
import numpy as np
from scipy.optimize import root
from embryo.noise_formation import cell_terms
P=Path('docs/fresh_identity_protocol.json');parent=json.loads(P.read_text()); p=parent['parameters'];scales=np.array([(p['vsg1']+p['vsg2'])/p['kdg'],(p['vsn1']+p['vsn2'])/p['kdn'],(p['vsfr1']+p['vsfr2'])/p['kdfr'],1.]);FOLD=.0662813505
folder=Path(sys.argv[1]);data=json.loads((folder/'readouts.json').read_text()); result=json.loads((folder/'result.json').read_text());err=[];checks=0

def ck(k,v):
 global checks
 checks+=1
 if not bool(v):err.append(k)

def rhs(x,F):
 G,N,R,E=x;pg,dg,pn,dn,pr,dr,de=cell_terms(p,G,N,R,E,F);return np.array([pg-dg,pn-dn,pr-dr,de])
for context in ('shared','ring'):
 for arm in ('baseline','ramp'):
  vals=[]; br=[]
  for solver in ('Radau','BDF'):
   with np.load(folder/'cases'/f'{context}-{arm}-uniform-{solver}.npz') as z:
    y=z['state'];t=z['times'];F=y[:,64] if context=='shared' else y[:,64:80].mean(axis=1);cells=y[:,:64].reshape(-1,16,4).mean(axis=1)
   vals.append(F); inds=np.flatnonzero(F>FOLD); index=int(inds[0]) if len(inds) else None
   rec=next(c for c in data['uniform_cases'] if (c['context'],c['arm'],c['solver'])==(context,arm,solver));b=rec['first_sampled_above_fixed_input_fold']; br.append(b)
   ck('max',abs(rec['signal_max']-F.max())<1e-14);ck('landmarks',all(abs(rec['signal_at_landmarks'][str(k)]-F[np.flatnonzero(t==k)[0]])<1e-14 for k in (0,100,200,300,400)))
   if index is None:ck('no above',b is None)
   elif index>0:
    ck('cross',b is not None and b['times']==[float(t[index-1]),float(t[index])] and np.allclose(b['ligand'],F[index-1:index+1],atol=1e-14,rtol=0))
    if b and b['prior_fixed_input_root']['nearby']:
     rr=root(lambda x:rhs(x,F[index-1]),cells[index-1],tol=1e-11)
     ck('nearby root independently verified',rr.success and np.max(abs(rhs(rr.x,F[index-1])))<=1e-10 and np.all(rr.x>=0) and np.all(rr.x<=scales) and np.max(abs((cells[index-1]-rr.x)/scales))<=.02)
  rec=next(r for r in data['paired_fold_brackets'] if r['context']==context and r['arm']==arm)
  delta=float(np.max(abs(vals[0]-vals[1])));margin=min(float(np.min(abs(x-FOLD))) for x in vals)
  if margin<=5*delta:expected='unresolved_solver_disagreement_at_threshold'
  elif all(br) and br[0]['times']==br[1]['times']:expected='bracketed_by_both_solvers_same_sample_interval'
  elif not any(br) and all(float(x.max())<FOLD for x in vals):expected='no_sampled_exceedance_both_solvers'
  else:expected='unresolved_solver_bracket_disagreement'
  ck('paired classification '+context+arm,rec['classification']==expected)
for r in data['modes']:
 with np.load(folder/'modes'/(r['mode']+'.npz')) as z:
  eig=z['instantaneous'];gain=z['gain'];times=z['times'];ix=np.flatnonzero(eig>0)
  ck('mode readout '+r['mode'],abs(r['max_instantaneous_real']-eig.max())<1e-14 and r['first_sampled_positive']==(float(times[ix[0]]) if len(ix) else None) and abs(r['max_gain']-gain.max())<1e-14)
out={'passed':not err,'checks':checks,'errors':err,'scope':'Sampled fixed-input fold reference and readouts; no inference of a population bifurcation or actual fold crossing','auditor_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
Path(__file__).with_name('readout-audit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2));sys.exit(bool(err))
