"""Matched-dose responses at archived pre-formation and formation checkpoints."""
import argparse
import inspect
import json
import os
import types
from pathlib import Path
import numpy as np
import torch
from . import native_development_response as native
from . import qualify_optimized_delayed as q
from .checkpoint_io import SinglePassOptimizedGpu, write_npz, WRITER
from .qualify_development_gpu import read, write, pin, digest

ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/development-response-timing')
TIMES=(18.,78.)

def source_frame(history, origin, chosen, dose):
    frames=[x for x in history if x['time']==origin]
    if len(frames)!=1: raise ValueError('Missing/duplicate source time')
    frame=frames[0];idx={k:frame['ids'].index(v) for k,v in chosen.items()}
    u=np.array(frame['chemistry']);v=np.array(frame['volumes'])
    safe=.1*min(v[idx[c]]*u[0,idx[d]] for c in idx for d in idx)
    if not np.isfinite(dose) or not 0<dose<=safe: raise ValueError('Late-assay dose exceeds early-state safety bound')
    return frame,idx

def check_pinned(path, hashes):
    found=[v for k,v in hashes.items() if Path(k).resolve()==path.resolve()]
    if len(found)!=1 or digest(path)!=found[0]: raise ValueError('Source evidence drift: '+str(path))

def prepare(root):
    if root.exists(): raise FileExistsError(root)
    af=Path('docs/native_development_response_assessment.json');accepted=read(af)
    if not accepted['scoped_native_development_response_accepted'] or digest(accepted['review_path'])!=accepted['review_sha256']: raise ValueError('Native response acceptance drift')
    parent_path=Path(accepted['root'])/'protocol.json';parent=read(parent_path)
    if digest(parent_path)!=accepted['protocol_sha256'] or q.provenance()!=parent['backend_provenance']: raise ValueError('Protocol/backend drift')
    ff=Path('docs/fresh_zygote_formation_assessment.json');fa=read(ff);review_path=Path(fa['independent_review']['path']);review=read(review_path)
    base=Path('output/studies/fresh-zygote-formation')
    if not fa['scoped_formation_timestep_accepted'] or digest(review_path)!=fa['independent_review']['sha256'] or digest(base/'protocol.json')!=fa['protocol_sha256']: raise ValueError('Formation acceptance drift')
    inputs=[af,Path(accepted['review_path']),parent_path,ff,review_path,base/'protocol.json',Path('docs/development_response_timing.md')]
    records=[]
    for seed in [1101,1102,1103]:
        selected=next(x for x in parent['selection'] if x['history']==seed)
        folder=base/f'h{seed}_polarity_fine';history_path=folder/'gpu-history.json'
        check_pinned(history_path,review['original_files_sha256']);inputs.append(history_path);history=read(history_path)
        if native.select_ids(history[-1]['chemistry'],history[-1]['ids'])!=selected['ids'] or history[-1]['time']!=78.: raise ValueError('Early selection mismatch')
        for origin in TIMES:
            frame,idx=source_frame(history,origin,selected['ids'],selected['dose'])
            source=folder/f'gpu-e{int(origin-18):02d}.npz';check_pinned(source,review['original_files_sha256']);inputs.append(source)
            with np.load(source) as z:
                u=np.stack((z['activator'],z['inhibitor']));e=z['chemical_correction'].copy();meta=json.loads(str(z['metadata']))
                if 'withdrawal' in z or 'numerical_backend' in z or meta['time']!=origin or meta['divisions']: raise ValueError('Expected untouched, nondividing source')
                if z['ids'].tolist()!=frame['ids']: raise ValueError('Source cell order')
            np.testing.assert_array_equal(u,frame['chemistry'])
            records.append(dict(seed=seed,origin=origin,source=source,u=u,e=e,v=np.array(frame['volumes']),idx=idx,chosen=selected['ids'],dose=selected['dose']))
    root.mkdir(parents=True)
    for origin in TIMES:
        stage=root/f't{int(origin)}';stage.mkdir();jobs=[];selection=[];stage_inputs=list(inputs)
        for n in [x for x in records if x['origin']==origin]:
            wrapped=stage/f"h{n['seed']}-native-baseline.npz"
            with np.load(n['source']) as z:data={k:z[k] for k in z.files}
            data['withdrawal']=np.array(json.dumps(dict(cell_id=n['chosen']['low'],origin=origin,duration=0.,final_scale=1.)))
            write_npz(wrapped,data,compression=1);stage_inputs.append(wrapped)
            selection.append(dict(history=n['seed'],ids=n['chosen'],selection_time=78.,challenge_time=origin,dose=n['dose'],native_chemistry=n['u'].tolist()))
            for context in ['low','high']:
                for state in [context,'high' if context=='low' else 'low']:
                    for sign,label in [(0,'control'),(-1,'minus'),(1,'plus')]:
                        c=n['idx'][context];d=n['idx'][state]
                        initial,cor,tr,actual=native.transplant(n['u'],n['e'],c,d,n['v'],n['dose'],sign)
                        for level,dt in q.baseline.old.LEVELS:
                            jobs.append(dict(key=f"h{n['seed']}_{context}_{state}_{label}_{level}",seed=n['seed'],recipient_context=context,state=state,level=level,dt=dt,source=str(wrapped.resolve()),source_sha256=digest(wrapped),native_source=str(n['source'].resolve()),native_source_sha256=digest(n['source']),cell=c,cell_id=n['chosen'][context],donor_cell=d,donor_cell_id=n['chosen'][state],initial=initial.tolist(),initial_correction=cor.tolist(),transfer_amounts=tr.tolist(),delivered=actual.tolist(),dose=n['dose'],pulse_amount=sign*n['dose'],sign=sign,origin=origin,stage='early_native_challenge',duration=0.,final_scale=1.))
        p={k:parent[k] for k in ['physical_limits','prefix_limits','prefix_steps','gpu_uuid','homologous_limits','interval','restart_elapsed','restart_steps','windows','waveform_max_error','backend_provenance']}
        p.update(jobs=jobs,selection=selection,duration=24.,new_paths=72,independent_histories=3,mechanical_branch='polarity',writer=WRITER,compression=1,source_sha256=pin([*Path('embryo').glob('*.py'),*Path('embryo').glob('*.cu'),Path('tests/test_development_response_timing.py')]),input_sha256=pin(set(stage_inputs)))
        write(stage/'protocol.json',p);write(stage/'status.json',dict(state='prepared',protocol_sha256=digest(stage/'protocol.json')))
    write(root/'protocol.json',dict(times=list(TIMES),paths=144,histories=[1101,1102,1103],stages_sha256=pin([root/f't{int(t)}'/'protocol.json' for t in TIMES]),late_reference=str(parent_path),late_reference_sha256=digest(parent_path)))
    write(root/'status.json',dict(state='prepared',total=144))

def start(j):
    if digest(j['source'])!=j['source_sha256']: raise ValueError('Wrapper changed')
    sim=SinglePassOptimizedGpu.from_baseline(j['source']);c=sim.config
    if sim.time!=j['origin'] or c.dt!=.001875 or len(sim.ids)!=16 or sim.host.divisions: raise ValueError('Early source mismatch')
    c.dt=j['dt'];c.steps=q.baseline.old.elapsed_steps(j['origin']+24.,c.dt);c.save_every=q.baseline.old.elapsed_steps(.15,c.dt)
    sim.step_number=q.baseline.old.elapsed_steps(j['origin'],c.dt);sim.host.step_number=sim.step_number;c.validate()
    sim.withdrawal=dict(cell_id=j['cell_id'],origin=j['origin'],duration=0.,final_scale=1.)
    for name,values in [('activator',j['initial'][0]),('inhibitor',j['initial'][1]),('chemical_correction',j['initial_correction'])]:
        getattr(sim,name).copy_(torch.tensor(values,dtype=torch.float64,device=sim.device))
    return sim

def adapted_source():
    source=inspect.getsource(q.baseline.old.run_path)
    for old,new in [('len(history)!=481','len(history)!=161'),('sim.time-258.',"sim.time-j['origin']")]:
        if source.count(old)!=1: raise ValueError('Runner drift')
        source=source.replace(old,new)
    return source

def run_path(root,j,p):
    old=q.baseline.old
    prefix=types.FunctionType(old.q.prefix.__code__,dict(old.q.prefix.__globals__,WithdrawalGpu=SinglePassOptimizedGpu),'early_prefix')
    adapter=types.SimpleNamespace(prefix=prefix,WithdrawalGpu=SinglePassOptimizedGpu,DevelopmentGpu=old.q.DevelopmentGpu)
    ns=dict(old.run_path.__globals__,start=start,DURATION=24.,q=adapter)
    exec(compile(adapted_source(),'<development-response-timing>','exec'),ns)
    return ns['run_path'](root,j,p)

run_stage=types.FunctionType(native.run.__code__,dict(native.run.__globals__,run_path=run_path),'run_stage')

def run(root):
    p=read(root/'protocol.json')
    if read(root/'status.json')['state']!='prepared': raise ValueError('Not a fresh launch')
    for path,h in p['stages_sha256'].items():
        if digest(path)!=h: raise ValueError('Stage protocol drift')
    if digest(p['late_reference'])!=p['late_reference_sha256']: raise ValueError('Late reference drift')
    done=0
    try:
        for origin in TIMES:
            stage=root/f't{int(origin)}';write(root/'status.json',dict(state='running',completed_prior_stages=done,total=144,current_stage=str(stage)))
            run_stage(stage);done+=72
        write(root/'status.json',dict(state='completed_pending_review',completed=done,total=144))
    except Exception as error:
        write(root/'status.json',dict(state='failed',completed_prior_stages=done,total=144,current_stage=str(stage),error=repr(error)));raise

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run']);parser.add_argument('--root',type=Path,default=ROOT)
    args=parser.parse_args();globals()[args.action](args.root)
