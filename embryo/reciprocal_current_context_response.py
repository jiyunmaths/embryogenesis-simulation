"""Reciprocal high-state current-context challenge using the lossless single-pass writer."""
import argparse
import fcntl
import os
import time
import types
from pathlib import Path
import numpy as np
import torch
from . import qualify_optimized_delayed as q
from .checkpoint_io import SinglePassOptimizedGpu, WRITER
from .qualify_development_gpu import read, write, pin, digest, verify
from .moving_equal_amount_response import add_amount, delivered_amount, rms, moving_waveform

ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/reciprocal-current-context-response')
SELECTED=(1101,1103)
start=types.FunctionType(q.start.__code__,dict(q.start.__globals__,OptimizedWithdrawalGpu=SinglePassOptimizedGpu),'start')
run_path=types.FunctionType(q.run_path.__code__,dict(q.run_path.__globals__,OptimizedWithdrawalGpu=SinglePassOptimizedGpu,start=start),'run_path')

def preparation(u,e,donor,de,cell,volumes,dose,sign):
    initial,cor=q.baseline.transfer(u,e,donor,de,cell)
    transferred=delivered_amount(u,e,initial,cor,volumes)
    after,ae=add_amount(initial,cor,cell,sign*dose,volumes[cell]) if sign else (initial.copy(),cor.copy())
    actual=delivered_amount(initial,cor,after,ae,volumes)
    expected=np.zeros_like(actual);expected[0,cell]=sign*dose
    if np.max(abs(actual-expected))>1e-10*dose:raise ValueError('Dose mismatch')
    return after,ae,transferred,actual

def prepare(root):
    if root.exists():raise FileExistsError(root)
    af=Path('docs/optimized_delayed_qualification_assessment.json');a=read(af)
    accepted=read('docs/current_context_response_assessment.json')
    if not accepted['scoped_current_context_response_accepted'] or digest(accepted['review_path'])!=accepted['review_sha256']:raise ValueError('Preceding review drift')
    io=Path('docs/checkpoint_io_assessment.json');b=read(io)
    if not a['scoped_optimized_delayed_accepted'] or not b['accepted_storage_only']:raise ValueError('Missing acceptance')
    base=Path(a['root']);parent=read(base/'protocol.json')
    if digest(a['review_path'])!=a['review_sha256'] or digest(base/'protocol.json')!=a['protocol_sha256'] or digest(b['report_path'])!=b['report_sha256']:raise ValueError('Evidence drift')
    if q.provenance()!=parent['backend_provenance']:raise ValueError('Backend drift')
    review=read(a['review_path']);inputs=[af,io,Path(a['review_path']),Path(b['report_path']),base/'protocol.json',Path('docs/reciprocal_current_context_response.md'),Path('docs/current_context_response_assessment.json')];jobs=[]
    for seed in SELECTED:
        for state in ['low','high']:
            for sign,label in [(0,'control'),(-1,'minus'),(1,'plus')]:
                for level,dt in q.baseline.old.LEVELS:
                    j=next(j for j in parent['jobs'] if (j['seed'],j['state'],j['level'])==(seed,state,level))
                    recipient=base/f'h{seed}_low_high_wait_{level}';donor=base/f'h{seed}_low_{state}_wait_{level}'
                    for folder in [recipient,donor]:
                        for name in ['final.npz','history.json']:
                            f=folder/name
                            if digest(f)!=review['evidence_sha256'][str(f.resolve())]:raise ValueError('Source changed '+str(f))
                            inputs.append(f)
                    source=recipient/'final.npz';ds=donor/'final.npz';h=read(recipient/'history.json')[-1];dh=read(donor/'history.json')[-1]
                    if h['ids']!=dh['ids'] or h['time']!=354. or dh['time']!=354. or h['ids'][j['cell']]!=j['cell_id']:raise ValueError('Correspondence')
                    u,e=q.baseline.checkpoint_chemistry(source);du,de=q.baseline.checkpoint_chemistry(ds)
                    initial,cor,tr,actual=preparation(u,e,du,de,j['cell'],np.array(h['volumes']),j['dose'],sign)
                    jobs.append(dict(j,key=f'h{seed}_high_{state}_{label}_{level}',recipient_context='high',stage='challenge',origin=354.,source=str(source),source_sha256=digest(source),donor=str(ds),donor_sha256=digest(ds),initial=initial.tolist(),initial_correction=cor.tolist(),transfer_amounts=tr.tolist(),delivered=actual.tolist(),sign=sign,pulse_amount=sign*j['dose'],duration=0.,final_scale=1.))
    p={k:parent[k] for k in ['physical_limits','prefix_limits','prefix_steps','gpu_uuid','homologous_limits','interval','restart_elapsed','restart_steps','windows','waveform_max_error','backend_provenance']}
    p.update(jobs=jobs,base=str(base),duration=24.,new_paths=24,independent_histories=2,writer=WRITER,compression=1,source_sha256=pin([*Path('embryo').glob('*.py'),*Path('embryo').glob('*.cu'),Path('tests/test_reciprocal_current_context_response.py')]),input_sha256=pin(set(inputs)))
    root.mkdir(parents=True);write(root/'protocol.json',p);write(root/'status.json',dict(state='prepared',protocol_sha256=digest(root/'protocol.json')))

def wave(root,seed,state,label,level):
 prefix=f'h{seed}_high_{state}';folder=root/f'{prefix}_{label}_{level}';control=root/f'{prefix}_control_{level}';j=read(folder/'result.json')['job'];h=read(folder/'history.json');hc=read(control/'history.json');v=np.array([x['volumes'] for x in h]);vc=np.array([x['volumes'] for x in hc]);cell=j['cell'];amount=j['pulse_amount']
 if len(h)!=161 or len(hc)!=161 or any(x['ids']!=y['ids'] or x['parents']!=y['parents'] or abs(x['time']-y['time'])>1e-10 for x,y in zip(h,hc)):raise ValueError('Control correspondence')
 with np.load(folder/'chemistry.npz') as z,np.load(control/'chemistry.npz') as c:
  t=z['times'].copy();np.testing.assert_array_equal(t,c['times']);w=moving_waveform(z['moving'],c['moving'],v,vc,cell,amount);np.testing.assert_allclose(w[0],[j['sign'],0],rtol=0,atol=1e-9)
  pr=q.baseline.old.frozen_solve(np.array(j['initial']),np.array(h[0]['delta']),cell,0.,1.,t,'Radau');cr=q.baseline.old.frozen_solve(np.array(hc[0]['chemistry']),np.array(hc[0]['delta']),cell,0.,1.,t,'Radau');error=float(abs(((pr[:,:,cell]-cr[:,:,cell])-(z['frozen'][:,:,cell]-c['frozen'][:,:,cell]))*v[0,cell]/abs(amount)).max())
 if error>1e-5:raise FloatingPointError('Frozen normalized solver disagreement')
 return t,w

def assess(root,p,seed):
    reports=[]
    for label in ['minus','plus']:
        waves={}
        for state in ['low','high']:
            for level in ['fine','refined']:
                t,w=wave(root,seed,state,label,level);waves[state,level]=w
        clock=max(float(abs(waves[s,'fine']-waves[s,'refined']).max()) for s in ['low','high'])
        if clock>p['waveform_max_error']:raise FloatingPointError('Response timestep mismatch')
        effects={l:waves['high',l]-waves['low',l] for l in ['fine','refined']}
        for window in p['windows']:
            keep=t<=window+1e-10;tt=t[keep];threshold=max(.01,5*rms((effects['fine']-effects['refined'])[keep],tt));d={l:rms(e[keep],tt) for l,e in effects.items()}
            if (d['fine']>threshold)!=(d['refined']>threshold):raise FloatingPointError('Classification disagreement')
            reports.append(dict(history=seed,label=label,window=window,distances=d,threshold=threshold,resolved=d['refined']>threshold,clock_waveform_max=clock))
    write(root/f'h{seed}-responses.json',reports)

def run(root):
    p=read(root/'protocol.json');s=read(root/'status.json')
    if s['state']!='prepared' or s['protocol_sha256']!=digest(root/'protocol.json'):raise ValueError('Not prepared')
    verify(p)
    if os.environ.get('CUDA_VISIBLE_DEVICES')!=p['gpu_uuid'] or q.provenance()!=p['backend_provenance']:raise ValueError('Device/backend drift')
    torch.set_num_threads(1);torch.backends.cuda.matmul.allow_tf32=False;done=0;began=time.monotonic()
    with (root/'run.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        try:
            for seed in SELECTED:
                for state in ['low','high']:
                    for sign in [0,-1,1]:
                        batch=[j for j in p['jobs'] if (j['seed'],j['state'],j['sign'])==(seed,state,sign)]
                        for j in batch:
                            write(root/'status.json',dict(state='running',completed=done,total=24,current=j['key'],seconds=time.monotonic()-began))
                            run_path(root,j,p);done+=1;print(j['key'],'PASS',flush=True)
                        q.baseline.pair_gate(root,batch,p)
                assess(root,p,seed)
            verify(p);write(root/'status.json',dict(state='completed_pending_review',completed=done,total=24,seconds=time.monotonic()-began))
        except Exception as e:
            write(root/'status.json',dict(state='failed',completed=done,error=repr(e),seconds=time.monotonic()-began));raise

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run']);parser.add_argument('--root',type=Path,default=ROOT);a=parser.parse_args();globals()[a.action](a.root)
