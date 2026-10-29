"""Challenge native developmental states selected at an earlier formation time."""
import argparse,fcntl,os,time,types,json
from pathlib import Path
import numpy as np
import torch
from . import current_context_response as low
from . import reciprocal_current_context_response as high
from . import qualify_optimized_delayed as q
from .checkpoint_io import SinglePassOptimizedGpu,write_npz,WRITER
from .qualify_development_gpu import read,write,pin,digest,verify
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/native-development-response')

def select_ids(chemistry,ids):
    a=np.asarray(chemistry)[0];ids=np.asarray(ids)
    if len(set(ids.tolist()))!=len(ids) or not np.isfinite(a).all() or np.any(a<=0):raise ValueError('Invalid formation state')
    lo=min(range(len(ids)),key=lambda i:(a[i],ids[i]));hi=min(range(len(ids)),key=lambda i:(-a[i],ids[i]))
    if lo==hi:raise ValueError('Uninformative formation state')
    return dict(low=int(ids[lo]),high=int(ids[hi]))

def transplant(u,e,recipient,donor,volume,dose,sign):
    du=u.copy();de=e.copy();du[:,recipient]=u[:,donor];de[:,recipient]=e[:,donor]
    return low.preparation(u,e,du,de,recipient,np.asarray(volume),dose,sign)

def prepare(root):
    if root.exists():raise FileExistsError(root)
    af=Path('docs/fresh_zygote_maintenance_assessment.json');a=read(af);mr=a['independent_review'];base=Path('output/studies/fresh-zygote-maintenance')
    if not a['scoped_maintenance_timestep_accepted'] or digest(mr['path'])!=mr['sha256'] or digest(base/'protocol.json')!=a['protocol_sha256']:raise ValueError('Native-source acceptance drift')
    review=read(mr['path']);inputs=[af,Path(mr['path']),base/'protocol.json',Path('docs/native_development_response.md')]
    for name,key in [('history1102_current_context','scoped_history1102_current_context_accepted'),('current_context_response','scoped_current_context_response_accepted'),('reciprocal_current_context_response','scoped_reciprocal_current_context_response_accepted')]:
        f=Path('docs')/(name+'_assessment.json');acc=read(f)
        if not acc[key] or digest(acc['review_path'])!=acc['review_sha256']:raise ValueError('Response acceptance drift')
        inputs.extend([f,Path(acc['review_path'])])
    reference=Path(read('docs/history1102_current_context_assessment.json')['root'])/'protocol.json';parent=read(reference);inputs.append(reference)
    if q.provenance()!=parent['backend_provenance']:raise ValueError('Numerical backend drift')
    native=[]
    for seed in [1101,1102,1103]:
        folder=base/f'h{seed}_polarity_fine';source=folder/'gpu-e180.npz';hist=folder/'gpu-history.json'
        for f in [source,hist]:
            matches=[v for k,v in review['original_files_sha256'].items() if Path(k).resolve()==f.resolve()]
            if len(matches)!=1 or digest(f)!=matches[0]:raise ValueError('Native evidence drift '+str(f))
            inputs.append(f)
        history=read(hist);first,last=history[0],history[-1]
        if first['time']!=78. or last['time']!=258. or first['ids']!=last['ids']:raise ValueError('Native history clock/IDs')
        chosen=select_ids(first['chemistry'],first['ids'])
        with np.load(source) as z:
            u=np.stack((z['activator'],z['inhibitor']));e=z['chemical_correction'].copy();ids=z['ids'].tolist();meta=json.loads(str(z['metadata']))
            if 'withdrawal' in z or 'numerical_backend' in z or meta['time']!=258.:raise ValueError('Expected untouched developmental endpoint')
        np.testing.assert_array_equal(u,last['chemistry'])
        v=np.asarray(last['volumes']);idx={state:ids.index(cell) for state,cell in chosen.items()}
        dose=.1*min(v[idx[c]]*u[0,idx[s]] for c in ['low','high'] for s in ['low','high'])
        native.append(dict(seed=seed,source=source,history=hist,chosen=chosen,idx=idx,u=u,e=e,v=v,dose=float(dose),selection_chemistry=first['chemistry']))
    root.mkdir(parents=True);jobs=[];selection=[]
    for n in native:
        # Lossless neutral schedule wrapper required by the mature checkpoint API.
        # No geometry, chemistry, correction or RNG field is changed.
        wrapped=root/f"h{n['seed']}-native-baseline.npz"
        with np.load(n['source']) as z:data={k:z[k] for k in z.files}
        data['withdrawal']=np.array(json.dumps(dict(cell_id=n['chosen']['low'],origin=258.,duration=0.,final_scale=1.)))
        write_npz(wrapped,data,compression=1);inputs.append(wrapped)
        selection.append(dict(history=n['seed'],ids=n['chosen'],selection_time=78.,challenge_time=258.,formation_chemistry=n['selection_chemistry'],native_chemistry=n['u'].tolist(),dose=n['dose']))
        for context in ['low','high']:
            for state in [context,'high' if context=='low' else 'low']:
                for sign,label in [(0,'control'),(-1,'minus'),(1,'plus')]:
                    c=n['idx'][context];d=n['idx'][state]
                    initial,cor,tr,actual=transplant(n['u'],n['e'],c,d,n['v'],n['dose'],sign)
                    for level,dt in q.baseline.old.LEVELS:
                        jobs.append(dict(key=f"h{n['seed']}_{context}_{state}_{label}_{level}",seed=n['seed'],recipient_context=context,state=state,level=level,dt=dt,source=str(wrapped.resolve()),source_sha256=digest(wrapped),native_source=str(n['source'].resolve()),native_source_sha256=digest(n['source']),cell=c,cell_id=n['chosen'][context],donor_cell=d,donor_cell_id=n['chosen'][state],initial=initial.tolist(),initial_correction=cor.tolist(),transfer_amounts=tr.tolist(),delivered=actual.tolist(),dose=n['dose'],pulse_amount=sign*n['dose'],sign=sign,origin=258.,stage='native_challenge',duration=0.,final_scale=1.))
    p={k:parent[k] for k in ['physical_limits','prefix_limits','prefix_steps','gpu_uuid','homologous_limits','interval','restart_elapsed','restart_steps','windows','waveform_max_error','backend_provenance']}
    p.update(jobs=jobs,selection=selection,duration=24.,new_paths=72,independent_histories=3,mechanical_branch='polarity',writer=WRITER,compression=1,source_sha256=pin([*Path('embryo').glob('*.py'),*Path('embryo').glob('*.cu'),Path('tests/test_native_development_response.py')]),input_sha256=pin(set(inputs)))
    write(root/'protocol.json',p);write(root/'status.json',dict(state='prepared',protocol_sha256=digest(root/'protocol.json')))

def start(j):
    if digest(j['source'])!=j['source_sha256']:raise ValueError('Wrapper changed')
    sim=SinglePassOptimizedGpu.from_baseline(j['source']);c=sim.config
    if sim.time!=258. or c.dt!=.001875 or len(sim.ids)!=16 or sim.host.divisions:raise ValueError('Native source mismatch')
    c.dt=j['dt'];c.steps=q.baseline.old.elapsed_steps(282.,c.dt);c.save_every=q.baseline.old.elapsed_steps(.15,c.dt)
    sim.step_number=q.baseline.old.elapsed_steps(258.,c.dt);sim.host.step_number=sim.step_number;c.validate()
    sim.withdrawal=dict(cell_id=j['cell_id'],origin=258.,duration=0.,final_scale=1.)
    sim.activator.copy_(torch.tensor(j['initial'][0],dtype=torch.float64,device=sim.device));sim.inhibitor.copy_(torch.tensor(j['initial'][1],dtype=torch.float64,device=sim.device));sim.chemical_correction.copy_(torch.tensor(j['initial_correction'],dtype=torch.float64,device=sim.device))
    return sim
run_path=types.FunctionType(q.run_path.__code__,dict(q.run_path.__globals__,OptimizedWithdrawalGpu=SinglePassOptimizedGpu,start=start),'native_path')

def run(root):
    p=read(root/'protocol.json');s=read(root/'status.json')
    if s['state']!='prepared' or s['protocol_sha256']!=digest(root/'protocol.json'):raise ValueError('Not prepared')
    verify(p)
    if os.environ.get('CUDA_VISIBLE_DEVICES')!=p['gpu_uuid'] or q.provenance()!=p['backend_provenance']:raise ValueError('Device/backend drift')
    torch.set_num_threads(1);torch.backends.cuda.matmul.allow_tf32=False;done=0;began=time.monotonic()
    with (root/'run.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        try:
            for seed in [1101,1102,1103]:
                for context in ['low','high']:
                    for state in [context,'high' if context=='low' else 'low']:
                        for sign in [0,-1,1]:
                            batch=[j for j in p['jobs'] if (j['seed'],j['recipient_context'],j['state'],j['sign'])==(seed,context,state,sign)]
                            for j in batch:
                                write(root/'status.json',dict(state='running',completed=done,total=72,current=j['key'],seconds=time.monotonic()-began));run_path(root,j,p);done+=1;print(j['key'],'PASS',flush=True)
                            q.baseline.pair_gate(root,batch,p)
                    module=low if context=='low' else high
                    module.assess(root,p,seed)
                    (root/f'h{seed}-responses.json').rename(root/f'h{seed}-{context}-responses.json')
            verify(p);write(root/'status.json',dict(state='completed_pending_review',completed=done,total=72,seconds=time.monotonic()-began))
        except Exception as e:
            write(root/'status.json',dict(state='failed',completed=done,error=repr(e),seconds=time.monotonic()-began));raise
if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run']);parser.add_argument('--root',type=Path,default=ROOT);a=parser.parse_args();globals()[a.action](a.root)
