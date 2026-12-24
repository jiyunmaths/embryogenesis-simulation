"""Independently verify post-result precision diagnostic without changing its gate."""
import argparse,json
from pathlib import Path
import numpy as np
from benchmarks.rim_nested_independent_audit import sha
from benchmarks.rim_force_metric_independent_audit import ROOT,load,build

ROUNDOFF=ROOT/'roundoff.json'
PRODUCER=ROOT/'result.json'
STEPS=[1e-4,3e-5,1e-5,3e-6,1e-6,3e-7,1e-7]

def totals(x,c,inter,typ):
 x=np.asarray(x,dtype=typ);keys={tuple(sorted(t)) for t in inter.tolist()};e=typ(0)
 for f in c:
  free=f[np.array([tuple(sorted(t)) not in keys for t in f.tolist()],bool)]
  a,b,d=x[free[:,0]],x[free[:,1]],x[free[:,2]];cross=np.cross(b-a,d-a)
  e+=np.sqrt(np.einsum('ij,ij->i',cross,cross)).sum(dtype=typ)/typ(2)
 a,b,d=x[inter[:,0]],x[inter[:,1]],x[inter[:,2]];cross=np.cross(b-a,d-a)
 e+=typ('2.4')*np.sqrt(np.einsum('ij,ij->i',cross,cross)).sum(dtype=typ)/typ(2)
 vols=[]
 for f in c:
  a,b,d=x[f[:,0]],x[f[:,1]],x[f[:,2]];vols.append(np.einsum('ij,ij->',a,np.cross(b,d))/typ(6))
 return np.asarray([e,*vols],dtype=typ)

def run():
 r=json.loads(ROUNDOFF.read_text()); prior=json.loads(PRODUCER.read_text())
 pins={'roundoff_source':r['source_sha256']==sha('benchmarks/rim_force_metric_roundoff.py'),'roundoff_protocol':r['protocol_sha256']==sha('docs/rim_force_metric_roundoff_protocol.md'),'original_report':r['original_report_sha256']==sha(PRODUCER)}
 result={}
 for name in ('doublet_coarse','doublet_fine'):
  x,c,inter=load(name);pins[name]=r['cases'][name]['fixture_sha256']==sha(ROOT/(name+'.npz'))==prior['arrays'][name]
  a=build(x,c,inter);d=np.random.default_rng(20261115).normal(size=x.shape);d/=np.linalg.norm(d);exact=np.r_[np.sum(a['g']*d),np.einsum('kij,ij->k',a['vg'],d)]
  actual={}
  for label,typ in [('float64',np.float64),('longdouble',np.longdouble)]:
   orig=r['cases'][name]['steps'][label]; assert [q['step'] for q in orig]==STEPS
   values=[]
   xx=x.astype(typ); dd=d.astype(typ)
   for h0,record in zip(STEPS,orig):
    h=typ(str(h0));est=np.asarray((totals(xx+h*dd,c,inter,typ)-totals(xx-h*dd,c,inter,typ))/(2*h),float)
    err=float(np.linalg.norm(est-exact)/max(np.linalg.norm(est),np.linalg.norm(exact),1e-30))
    values.append(dict(step=h0,relative_error=err,producer_estimate_max_difference=float(np.max(np.abs(est-record['estimate'])))))
   actual[label]=values
  result[name]=dict(analytic_max_difference=float(abs(exact-r['cases'][name]['analytic']).max()),grid=actual,original_float64_record=prior['derivative_checks'][name]['relative_error'],original_gate_failed=prior['derivative_checks'][name]['relative_error']>1e-7,independent_original_step_failed=actual['float64'][4]['relative_error']>1e-7)
 maxld=max(v['producer_estimate_max_difference'] for q in result.values() for v in q['grid']['longdouble'])
 return dict(scope='independent post-result roundoff diagnosis, preserving the failed original gate',roundoff_sha256=sha(ROUNDOFF),self_sha256=sha(__file__),pins=pins,float64_eps=float(np.finfo(np.float64).eps),longdouble_eps=float(np.finfo(np.longdouble).eps),cases=result,longdouble_estimate_max_difference=maxld,passed_audit=bool(all(pins.values()) and np.finfo(np.longdouble).eps<np.finfo(np.float64).eps and maxld<1e-9 and all(q['original_gate_failed'] and q['independent_original_step_failed'] for q in result.values())))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',required=True);args=p.parse_args();r=run()
 with open(args.output,'x') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
 print(json.dumps(r,indent=2,allow_nan=False))
