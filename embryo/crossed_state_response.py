"""Factorial target chemistry/context response with evolving finite neighbors."""
import argparse,time
from pathlib import Path
import numpy as np
from .equal_amount_state_response import solve,amount_pulse,waveform,rms,TIMES
from .qualify_development_gpu import read,write,pin,digest,verify
from .output_paths import study_output
ROOT=study_output('crossed-state-response')

def transplant(recipient,donor,cell,donor_cell,volumes):
 u=np.asarray(recipient,dtype=float).copy();donor=np.asarray(donor,dtype=float);v=np.asarray(volumes,dtype=float)
 if u.shape!=(2,len(v)) or donor.ndim!=2 or donor.shape[0]!=2 or not 0<=cell<u.shape[1] or not 0<=donor_cell<donor.shape[1] or not np.isfinite(u).all() or not np.isfinite(donor).all() or not np.isfinite(v).all() or np.any(u<=0) or np.any(donor<=0) or np.any(v<=0):raise ValueError('Invalid transplant')
 before=u.copy();u[:,cell]=donor[:,donor_cell];return u,(u-before)*v[None,:]

def contrasts(w):
 # Keys are (recipient context, target starting state).
 return dict(state_in_low=w['low','high']-w['low','low'],state_in_high=w['high','high']-w['high','low'],context_at_low=w['high','low']-w['low','low'],context_at_high=w['high','high']-w['low','high'],interaction=w['high','high']-w['high','low']-w['low','high']+w['low','low'])

def prepare(root):
 if root.exists():raise FileExistsError(root)
 ap=Path('docs/moving_equal_amount_response_assessment.json');a=read(ap);assert a['scoped_moving_equal_amount_response_accepted'] and digest(a['review_path'])==a['review_sha256'];parent=Path(a['root'])/'protocol.json';assert digest(parent)==a['protocol_sha256'];pp=read(parent);review=read(a['review_path']);inputs=[ap,Path(a['review_path']),parent,Path('docs/crossed_state_response.md')];contexts=[]
 for seed in [1101,1102,1103]:
  rows={}
  for b in ['low','high']:
   j=next(j for j in pp['jobs'] if j['seed']==seed and j['start_branch']==b and j['level']=='refined');f=Path(j['control'])/'history.json';assert digest(f)==pp['input_sha256'][str(f.resolve())];inputs.append(f);row=read(f)[0];assert row['time']==330.;rows[b]=(row,row['ids'].index(j['cell_id']))
  batch=[]
  for context in ['low','high']:
   row,cell=rows[context];v=np.array(row['volumes']);d=np.array(row['delta']);assert abs(v@d).max()<1e-10 and abs(d.sum(1)).max()<1e-10
   for state in ['low','high']:
    donor,dc=rows[state];assert donor['ids'][dc]==row['ids'][cell];u,exchange=transplant(row['chemistry'],donor['chemistry'],cell,dc,v)
    batch.append(dict(key=f'h{seed}_{context}_{state}',history=seed,context=context,state=state,cell=cell,cell_id=row['ids'][cell],ids=row['ids'],initial=u.tolist(),recipient_initial=row['chemistry'],donor_target=np.array(donor['chemistry'])[:,dc].tolist(),volumes=v.tolist(),delta=d.tolist(),transfer_amounts=exchange.tolist()))
  dose=.1*min(c['initial'][0][c['cell']]*c['volumes'][c['cell']] for c in batch)
  for c in batch:c['dose']=dose
  contexts.extend(batch)
 p=dict(contexts=contexts,independent_histories=3,trajectories=36,windows=[6.,24.],times=TIMES.tolist(),source_sha256=pin([Path(__file__),Path('embryo/equal_amount_state_response.py'),Path('embryo/output_paths.py'),Path('embryo/attribute_persistence.py'),Path('embryo/feedback_endpoint_bistability.py'),Path('tests/test_crossed_state_response.py')]),input_sha256=pin(inputs),output_root=str(root.resolve()))
 root.mkdir(parents=True);write(root/'protocol.json',p);write(root/'status.json',dict(state='prepared',protocol_sha256=digest(root/'protocol.json')))

def run(root):
 p=read(root/'protocol.json');assert read(root/'status.json')['state']=='prepared';verify(p);began=time.monotonic();results=[];data={}
 try:
  for c in p['contexts']:
   write(root/'status.json',dict(state='running',completed=len(results),total=12,current=c['key']));folder=root/c['key'];folder.mkdir();arrays=dict(times=TIMES);trials=[]
   for sign in [0,-1,1]:
    u,delivered=amount_pulse(c['initial'],c['volumes'],c['cell'],sign*c['dose']);key={0:'control',-1:'minus',1:'plus'}[sign]
    for method,label in [('DOP853','dop'),('Radau','radau')]:arrays[key+'_'+label]=solve(u,np.array(c['delta']),method)
    error=float(abs(np.log(arrays[key+'_dop']/arrays[key+'_radau'])).max())
    if error>1e-5:raise FloatingPointError('ODE gate')
    trials.append(dict(sign=sign,delivered=delivered,solver_log_error=error))
   np.savez_compressed(folder/'paths.npz',**arrays);data[c['key']]=arrays;r=dict(context=c,trials=trials,paths_sha256=digest(folder/'paths.npz'));results.append(r);write(folder/'result.json',r)
  comparisons=[];relaxation=[]
  for seed in [1101,1102,1103]:
   cs=[c for c in p['contexts'] if c['history']==seed]
   for context in ['low','high']:
    a,b=[next(c for c in cs if c['context']==context and c['state']==state) for state in ['low','high']];x,y=[data[c['key']]['control_dop'] for c in [a,b]];cell=a['cell']
    relaxation.append(dict(history=seed,context=context,target_log_rms_at_0_6_24=[float(np.sqrt(np.mean(np.log(x[k,:,cell]/y[k,:,cell])**2))) for k in [0,40,160]]))
   for sign,key in [(-1,'minus'),(1,'plus')]:
    waves={m:{} for m in ['dop','radau']};err=0.
    for c in cs:
     z=data[c['key']];pair=(c['context'],c['state'])
     for m in waves:waves[m][pair]=waveform(z[key+'_'+m],z['control_'+m],c['volumes'][c['cell']],c['cell'],sign*c['dose'])
     err=max(err,float(abs(waves['dop'][pair]-waves['radau'][pair]).max()))
    if err>1e-5:raise FloatingPointError('Normalized waveform gate')
    effects={m:contrasts(w) for m,w in waves.items()}
    for window in p['windows']:
     keep=TIMES<=window+1e-10;t=TIMES[keep]
     for effect in effects['dop']:
      uncertainty=rms((effects['dop'][effect]-effects['radau'][effect])[keep],t);threshold=max(.01,5*uncertainty);values={m:rms(effects[m][effect][keep],t) for m in effects}
      if (values['dop']>threshold)!=(values['radau']>threshold):raise FloatingPointError('Classification disagreement')
      comparisons.append(dict(history=seed,sign=sign,window=window,effect=effect,distances=values,threshold=threshold,resolved=values['dop']>threshold,solver_waveform_max=err))
  verify(p);write(root/'summary.json',dict(results=results,comparisons=comparisons,relaxation=relaxation,seconds=time.monotonic()-began));write(root/'status.json',dict(state='completed_pending_review',completed=12,trajectories=36,seconds=time.monotonic()-began))
 except Exception as e:write(root/'status.json',dict(state='failed',completed=len(results),error=repr(e)));raise
if __name__=='__main__':
 parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run']);parser.add_argument('--root',type=Path,default=ROOT);a=parser.parse_args();globals()[a.action](a.root)
