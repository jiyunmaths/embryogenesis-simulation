"""Resume only missing paths; preserve partial evidence and the pinned solver."""
import sys,os,fcntl,time,shutil,json
from pathlib import Path
from datetime import datetime
from zoneinfo import ZoneInfo
sys.path.insert(0,str(Path(__file__).resolve().parents[3]))
import torch
from embryo import development_response_timing as study
from embryo.qualify_development_gpu import read,write,verify,digest
root=study.ROOT;stage=root/'t78';p=read(stage/'protocol.json');master=read(root/'protocol.json')
old_status=read(stage/'status.json');stamp=datetime.now(ZoneInfo('America/New_York')).strftime('%Y%m%dT%H%M%S')

def preflight():
    for f,h in master['stages_sha256'].items():
        if digest(f)!=h:raise ValueError('Stage protocol drift')
    if digest(master['late_reference'])!=master['late_reference_sha256']:raise ValueError('Reference drift')
    if read(root/'t18/status.json')['state']!='completed_pending_review':raise ValueError('First stage incomplete')
    counts={}
    for d in [root/'t18',stage]:
        protocol=read(d/'protocol.json');count=0;missing=False
        for j in protocol['jobs']:
            folder=d/j['key'];rf=folder/'result.json'
            if (folder/'failure.json').exists():raise ValueError('Recorded numerical failure requires review')
            if not rf.exists():missing=True;continue
            if missing:raise ValueError('Noncontiguous results')
            r=read(rf)
            if not r['passed'] or r['job']!=j or r['protocol_sha256']!=digest(d/'protocol.json'):raise ValueError('Completed result mismatch')
            if r['final_time']!=j['origin']+24 or r['exact_restart_elapsed']!=protocol['restart_elapsed']:raise ValueError('Incomplete path')
            if not all(Path(f).is_file() for f in r['evidence_sha256']):raise ValueError('Missing completed evidence')
            count+=1
        counts[d.name]=count
    if counts!={'t18':72,'t78':34}:raise ValueError('Unexpected restart position '+str(counts))
    return counts

if '--check' in sys.argv:
    print(json.dumps(preflight()));sys.exit(0)
with (root/'resume.lock').open('w') as outer,(stage/'run.lock').open('w') as lock:
    fcntl.flock(outer,fcntl.LOCK_EX|fcntl.LOCK_NB);fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    counts=preflight();verify(p)
    if os.environ.get('CUDA_VISIBLE_DEVICES')!=p['gpu_uuid'] or study.q.provenance()!=p['backend_provenance']:raise ValueError('Backend/device drift')
    torch.set_num_threads(1);torch.backends.cuda.matmul.allow_tf32=False
    saved=root/'interrupted'/stamp;saved.mkdir(parents=True)
    for name in ['status.json','runner.log']:
        if (root/name).exists():shutil.copy2(root/name,saved/('root-'+name))
    shutil.copy2(stage/'status.json',saved/'t78-status.json')
    partial=stage/p['jobs'][counts['t78']]['key']
    if partial.exists():shutil.move(str(partial),str(saved/partial.name))
    done=counts['t78'];began=time.monotonic();prior=float(old_status['seconds'])
    write(root/'status.json',dict(state='running',completed_prior_stages=72,total=144,current_stage=str(stage),relaunch=stamp))
    print('VERIFIED INPUTS; REUSING 106 COMPLETE PATHS; PARTIAL PRESERVED',saved,flush=True)
    try:
        for seed in [1101,1102,1103]:
            for context in ['low','high']:
                for state in [context,'high' if context=='low' else 'low']:
                    for sign in [0,-1,1]:
                        batch=[j for j in p['jobs'] if (j['seed'],j['recipient_context'],j['state'],j['sign'])==(seed,context,state,sign)]
                        for j in batch:
                            if (stage/j['key']/'result.json').exists():continue
                            write(stage/'status.json',dict(state='running',completed=done,total=72,current=j['key'],seconds=prior+time.monotonic()-began,relaunch=stamp))
                            study.run_path(stage,j,p);done+=1;print(j['key'],'PASS',flush=True)
                        study.q.baseline.pair_gate(stage,batch,p)
                module=study.native.low if context=='low' else study.native.high
                module.assess(stage,p,seed)
                (stage/f'h{seed}-responses.json').replace(stage/f'h{seed}-{context}-responses.json')
        verify(p)
        write(stage/'status.json',dict(state='completed_pending_review',completed=done,total=72,seconds=prior+time.monotonic()-began,relaunch=stamp))
        write(root/'status.json',dict(state='completed_pending_review',completed=72+done,total=144,relaunch=stamp))
    except Exception as error:
        write(stage/'status.json',dict(state='failed',completed=done,total=72,error=repr(error),seconds=prior+time.monotonic()-began,relaunch=stamp))
        write(root/'status.json',dict(state='failed',completed_prior_stages=72,total=144,current_stage=str(stage),error=repr(error),relaunch=stamp));raise
