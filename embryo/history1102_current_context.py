"""Guarded optimized wait replay and both current-context assays for history 1102."""
import argparse,fcntl,inspect,os,time,types
from pathlib import Path
import numpy as np
import torch
from . import qualify_optimized_delayed as q
from . import current_context_response as low
from . import reciprocal_current_context_response as high
from .checkpoint_io import SinglePassOptimizedGpu,WRITER
from .qualify_development_gpu import read,write,pin,digest,verify
from .moving_equal_amount_response import rms
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/history1102-current-context')
start=low.start
run_path=low.run_path

def prepare(root):
    if root.exists():raise FileExistsError(root)
    accepted=[];inputs=[Path('docs/history1102_current_context.md')]
    for name,key in [('moving_delayed_response','scoped_moving_delayed_response_accepted'),('optimized_delayed_qualification','scoped_optimized_delayed_accepted'),('current_context_response','scoped_current_context_response_accepted'),('reciprocal_current_context_response','scoped_reciprocal_current_context_response_accepted')]:
        f=Path('docs')/(name+'_assessment.json');a=read(f)
        if not a[key] or digest(a['review_path'])!=a['review_sha256']:raise ValueError('Acceptance drift')
        accepted.append(a);inputs.extend([f,Path(a['review_path'])])
    a,opt=accepted[:2];base=Path(a['root']);parent=read(base/'protocol.json');qualified=read(Path(opt['root'])/'protocol.json')
    if digest(base/'protocol.json')!=a['protocol_sha256'] or digest(Path(opt['root'])/'protocol.json')!=opt['protocol_sha256'] or qualified['backend_provenance']!=q.provenance():raise ValueError('Protocol/backend drift')
    inputs.extend([base/'protocol.json',Path(opt['root'])/'protocol.json']);review=read(a['review_path']);waits=[];checked=set()
    for j in parent['jobs']:
        if j['seed']!=1102 or j['context']!='low':continue
        for label in ['wait','control','minus','plus']:
            folder=base/j['key'].replace('_wait_',f'_{label}_')
            for name in ['prepared.npz','final.npz','history.json','chemistry.npz','result.json']:
                f=folder/name
                if f not in checked:
                    if digest(f)!=review['evidence_sha256'][str(f.resolve())]:raise ValueError('Original evidence changed '+str(f))
                    inputs.append(f);checked.add(f)
        source=base/j['key']/'prepared.npz';waits.append(dict(j,source=str(source),source_sha256=digest(source)))
    if len(waits)!=4:raise ValueError('Expected four waiting paths')
    p={k:qualified[k] for k in ['physical_limits','prefix_limits','prefix_steps','gpu_uuid','homologous_limits','interval','restart_elapsed','restart_steps','windows','waveform_max_error','backend_provenance','backend_limits','phase_limit','backend_waveform_limit']}
    p.update(jobs=waits,base=str(base),duration=24.,new_paths=28,scientific_paths=24,independent_histories=1,writer=WRITER,compression=1,source_sha256=pin([*Path('embryo').glob('*.py'),*Path('embryo').glob('*.cu'),Path('tests/test_history1102_current_context.py')]),input_sha256=pin(set(inputs)))
    root.mkdir(parents=True);write(root/'protocol.json',p);write(root/'status.json',dict(state='prepared',protocol_sha256=digest(root/'protocol.json')))

def reference_key(j):
    return j['key'] if j['stage']=='wait' else f"h1102_low_{j['state']}_{ {0:'control',-1:'minus',1:'plus'}[j['sign']]}_{j['level']}"

def compare_reference(root,j,p):
    folder=root/j['key'];ref=Path(p['base'])/reference_key(j)
    errors=q.compare_history(read(ref/'history.json'),read(folder/'history.json'),p['backend_limits'])
    with np.load(ref/'final.npz') as a,np.load(folder/'final.npz') as b:
        visible=float(abs(a['phi']-b['phi']).max());effective=float(abs(a['phi'].astype(float)+a['phase_carry']-b['phi'].astype(float)-b['phase_carry']).max())
    if max(visible,effective)>p['phase_limit']:raise FloatingPointError('Backend phase discrepancy')
    write(root/(j['key']+'-backend.json'),dict(reference=str(ref),errors=errors,visible_phase=visible,effective_phase=effective))

def challenge_job(root,p,context,state,sign,level):
    source=root/f'h1102_low_{context}_wait_{level}';donor=root/f'h1102_low_{state}_wait_{level}'
    for folder in [source,donor]:
        r=read(folder/'result.json')
        if not r['passed'] or digest(folder/'final.npz')!=r['evidence_sha256'][str((folder/'final.npz').resolve())]:raise ValueError('Wait endpoint drift')
    j=next(x for x in p['jobs'] if x['state']==state and x['level']==level);h=read(source/'history.json')[-1];dh=read(donor/'history.json')[-1]
    if h['ids']!=dh['ids'] or h['time']!=354. or dh['time']!=354.:raise ValueError('Wait correspondence')
    u,e=q.baseline.checkpoint_chemistry(source/'final.npz');du,de=q.baseline.checkpoint_chemistry(donor/'final.npz')
    initial,cor,tr,actual=low.preparation(u,e,du,de,j['cell'],np.array(h['volumes']),j['dose'],sign)
    label={0:'control',-1:'minus',1:'plus'}[sign]
    return dict(j,key=f'h1102_{context}_{state}_{label}_{level}',recipient_context=context,stage='challenge',origin=354.,source=str(source/'final.npz'),source_sha256=digest(source/'final.npz'),donor=str(donor/'final.npz'),donor_sha256=digest(donor/'final.npz'),initial=initial.tolist(),initial_correction=cor.tolist(),transfer_amounts=tr.tolist(),delivered=actual.tolist(),sign=sign,pulse_amount=sign*j['dose'],duration=0.,final_scale=1.)

def assess(root,p,context):
    wave=q.wave if context=='low' else high.wave;reports=[]
    for label in ['minus','plus']:
        waves={}
        for state in ['low','high']:
            for level in ['fine','refined']:
                t,w=wave(root,1102,state,label,level);waves[state,level]=w
        clock=max(float(abs(waves[s,'fine']-waves[s,'refined']).max()) for s in ['low','high'])
        if clock>p['waveform_max_error']:raise FloatingPointError('Waveform timestep discrepancy')
        # The sham is identical in preparation to the original delayed challenge.
        for level in ['fine','refined']:
            ot,ow=q.wave(Path(p['base']),1102,context,label,level);np.testing.assert_array_equal(t,ot)
            error=float(abs(waves[context,level]-ow).max())
            if error>p['backend_waveform_limit']:raise FloatingPointError('Sham backend waveform discrepancy')
            write(root/f'h1102_{context}_{label}_{level}-sham-waveform.json',dict(max_error=error,limit=p['backend_waveform_limit']))
        effects={l:waves['high',l]-waves['low',l] for l in ['fine','refined']}
        for window in p['windows']:
            keep=t<=window+1e-10;tt=t[keep];threshold=max(.01,5*rms((effects['fine']-effects['refined'])[keep],tt));d={l:rms(v[keep],tt) for l,v in effects.items()}
            if (d['fine']>threshold)!=(d['refined']>threshold):raise FloatingPointError('Classification mismatch')
            reports.append(dict(history=1102,recipient_context=context,label=label,window=window,distances=d,threshold=threshold,resolved=d['refined']>threshold,clock_waveform_max=clock))
    write(root/f'h1102-{context}-responses.json',reports)

def run(root):
    p=read(root/'protocol.json');s=read(root/'status.json')
    if s['state']!='prepared' or s['protocol_sha256']!=digest(root/'protocol.json'):raise ValueError('Not prepared')
    verify(p)
    if os.environ.get('CUDA_VISIBLE_DEVICES')!=p['gpu_uuid'] or q.provenance()!=p['backend_provenance']:raise ValueError('Device/backend drift')
    torch.set_num_threads(1);torch.backends.cuda.matmul.allow_tf32=False;done=0;began=time.monotonic()
    def execute(j,compare=False):
        nonlocal done
        write(root/'status.json',dict(state='running',completed=done,total=28,current=j['key'],seconds=time.monotonic()-began));write(root/(j['key']+'-registered.json'),j)
        run_path(root,j,p)
        if compare:compare_reference(root,j,p)
        done+=1;print(j['key'],'PASS',flush=True)
    with (root/'run.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        try:
            for state in ['low','high']:
                batch=[j for j in p['jobs'] if j['state']==state]
                for j in batch:execute(j,True)
                q.baseline.pair_gate(root,batch,p)
            write(root/'wait-qualification.json',dict(passed=True,paths=4,scope='History1102 low-context wait, both target states and clocks; challenge gates still required'))
            for context in ['low','high']:
                for state in [context, 'high' if context=='low' else 'low']:
                    for sign in [0,-1,1]:
                        batch=[challenge_job(root,p,context,state,sign,level) for level in ['fine','refined']]
                        for j in batch:execute(j,context==state)
                        q.baseline.pair_gate(root,batch,p)
                assess(root,p,context)
            verify(p);write(root/'status.json',dict(state='completed_pending_review',completed=done,total=28,seconds=time.monotonic()-began))
        except Exception as e:
            write(root/'status.json',dict(state='failed',completed=done,error=repr(e),seconds=time.monotonic()-began));raise

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run']);parser.add_argument('--root',type=Path,default=ROOT);a=parser.parse_args();globals()[a.action](a.root)
