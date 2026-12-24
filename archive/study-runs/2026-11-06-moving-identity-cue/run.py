"""Registered finite cue/withdrawal pilot on a moving, dividing tissue.

One dedicated GPU path at a time; independent CPU amount references overlap.
All large data and temporary prefix fields live in the declared data4 root.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import traceback

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))
CONFIG = REPO/'docs/moving_identity_cue_config.json'


def now():
    return datetime.now(timezone.utc).isoformat()


def read(path):
    return json.loads(Path(path).read_text())


def write(path, value):
    import numpy as np
    def convert(x):
        if isinstance(x, np.ndarray): return convert(x.tolist())
        if isinstance(x, np.generic): return convert(x.item())
        if isinstance(x, dict): return {str(k):convert(v) for k,v in x.items()}
        if isinstance(x, (list,tuple)): return [convert(v) for v in x]
        return x
    path=Path(path); temp=path.with_suffix(path.suffix+'.tmp')
    temp.write_text(json.dumps(convert(value),indent=2,allow_nan=False)+'\n'); temp.replace(path)


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()


def verify(protocol):
    for path,digest in protocol['pinned_sha256'].items():
        if sha(path)!=digest: raise ValueError('Pinned source changed: '+path)


def prepare(config_path=CONFIG):
    import numpy as np
    c=read(config_path); root=Path(c['root'])
    if root.exists(): raise FileExistsError('New study root required: '+str(root))
    source=Path(c['source']); review=read(source/'review.json')
    if not review['aggregate_accepted'] or not review['cell_specific_claims_qualified']:
        raise ValueError('Qualified entry required')
    # Frozen snapshots are independent exports of these exact quiet checkpoints.
    jobs=[]; inputs=[source/'review.json', source/'protocol.json', Path(c['frozen_source'])/'protocol.json']
    active=source.parents[0].with_name('whole-generation-formation-h1203-memory-recovery')/'division'
    for clock in ('fine','refined'):
        path=source/f'h1203_no_division_{clock}'/'final.npz'
        snapfile=Path(c['frozen_source'])/'snapshots'/f'mothers32_{clock}.json'
        snap=read(snapfile)
        if Path(snap['source']).resolve()!=path.resolve(): raise ValueError('Frozen/source checkpoint mismatch')
        accepted=read(path.parent/'result.json')
        if not accepted['passed'] or accepted['files']['final.npz']!=sha(path):
            raise ValueError('Source checkpoint differs from its accepted path result')
        if clock=='fine': c['chemistry']=snap['config']
        elif c['chemistry']!=snap['config']: raise ValueError('Chemistry mismatch')
        with np.load(path,allow_pickle=False) as z:
            meta=json.loads(str(z['metadata']))
            if meta['time']!=c['origin'] or len(z['ids'])!=32: raise ValueError('Wrong quiet entry')
            dt=meta['config']['dt']
            if meta['config']['max_cells']!=64: raise ValueError('Wrong generation capacity')
        inputs += [path,path.parent/'history.json',path.parent/'result.json',snapfile,
                   active/f'h1203_division_{clock}'/'active-late.npz']
        for mode in ('no_division','division'):
            for case in ('sham','high'):
                jobs.append(dict(key=f'{mode}__{case}__{clock}', mode=mode, case=case,
                                 clock=clock, source=str(path), dt=dt))
    # Quiet matched controls precede their challenged paths; clocks are paired.
    jobs.sort(key=lambda j: (j['mode']=='division', j['case']=='high', j['clock']=='refined'))
    files=[config_path,REPO/'docs/moving_identity_cue.md']
    files+=list((REPO/'embryo').rglob('*.py'))
    files+=list((REPO/'embryo').rglob('*.cu'))
    files+=list((REPO/'embryo').rglob('*.cpp'))
    files+=list(HERE.glob('*.py'))+list((REPO/'tests').glob('test_moving_cue*.py'))
    files+=[HERE/'tests.json']
    files+=list((REPO/'archive/benchmarks/2026-11-06-development-speed').glob('*.py'))
    files+=list((REPO/'archive/benchmarks/2026-11-06-development-speed').glob('*.cu'))
    files+=list((REPO/'archive/benchmarks/2026-11-06-development-speed').glob('*.so'))
    pins={str(Path(p).resolve()):sha(p) for p in sorted(set(files+inputs))}
    root.mkdir(parents=True)
    for name in ('paths','references','validation','frozen'): (root/name).mkdir()
    protocol=dict(schema=1,created_utc=now(),config=c,jobs=jobs,pinned_sha256=pins,
        independent_histories=1,history=1203,source_review=str(source/'review.json'),
        scope='Bounded high-ligand 3+3 pilot; matched frozen/moving/no-division/division; no autonomy claim')
    write(root/'protocol.json',protocol)
    write(root/'status.json',dict(state='prepared',created_utc=now(),jobs=8,independent_references=32))
    return root


def effective(value, correction):
    import numpy as np
    return np.asarray(value.detach().cpu().numpy().astype(np.longdouble)-
                      correction.detach().cpu().numpy().astype(np.longdouble),dtype=float)


def cue_spec(c,case):
    return dict(onset=c['origin'],withdrawal=c['withdrawal'],delivery_start=c['delivery_start'],
        reservoir_capacity_ratio=c['reservoir_capacity_ratio'],
        reservoir_concentration=c['reservoir_concentrations'][case],exchange_rate=c['exchange_rate'])


def save_native_window(folder, sim, origin):
    import numpy as np
    arrays={}; epochs=[]
    for epoch in sim.native_epochs:
        keep=[row for row in epoch if row[0]>=origin-1e-12]
        if keep: epochs.append(keep)
    for k,epoch in enumerate(epochs):
        arrays.update({f'times_{k}':np.array([x[0] for x in epoch]),
            f'ids_{k}':np.array(epoch[0][1]),f'volumes_{k}':np.array([x[2] for x in epoch]),
            f'graphs_{k}':np.array([x[3] for x in epoch])})
    np.savez_compressed(folder/'native-geometry.npz',**arrays)


def gpu_worker(root,key):
    import gc
    import numpy as np
    import torch
    from embryo.moving_cue_gpu import MovingCueGpu, fingerprint
    from embryo.fresh_regulatory_assays import observe,event_gate
    from embryo.proliferation_assays import schedule
    from gpu_probe import probe
    root=Path(root); p=read(root/'protocol.json'); verify(p); c=p['config']; lim=c['limits']
    if os.environ.get('CUDA_VISIBLE_DEVICES')!=c['gpu_uuid']: raise ValueError('Dedicated GPU required')
    job=next(j for j in p['jobs'] if j['key']==key); folder=root/'paths'/key; folder.mkdir()
    torch.set_num_threads(1)
    due=schedule([format(i,'05b') for i in range(32)], c['first_due'],c['due_spacing'],c['schedule_seed'])
    sim=MovingCueGpu.from_source(job['source'],job['mode'],cue_spec(c,job['case']),case=job['case'],
                                origin=c['origin'],due=due)
    r=sim.regulatory; first_events=len(r.events); first_mechanical=len(sim.event_audits)
    if first_events!=first_mechanical: raise ValueError('Source mechanical/chemical event streams differ')
    start=time.monotonic(); history=[]; pending=[]; names=set(); visited={32}; count=first_events
    maximum=0.; minimum=float('inf'); substep=0.; last=-30.
    initial=dict(initial_amounts=effective(r.amounts[2],r.corrections[2])[0],
        initial_budgets=effective(r.budgets[2],r.budget_corrections[2])[0],initial_transfer=0.,
        secretion=r.q.cpu().numpy(),uptake=r.u.cpu().numpy(),config=dict(c,
            reservoir_capacity=r.reservoir_capacity,initial_reservoir_amount=float(r.reservoir[2][0]),
            connected_start=c['origin'],withdrawal_time=c['withdrawal'],end_time=c['end'],
            delivery_start_time=c['delivery_start'],case=job['case']))
    write(folder/'initial-reference.json',initial)
    every=round(c['interval']/sim.config.dt); steps=round((c['end']-c['origin'])/sim.config.dt)
    checkpoint_every=round(c['checkpoint_interval']/sim.config.dt)
    if abs(steps*sim.config.dt-(c['end']-c['origin']))>1e-12: raise ValueError('Inexact horizon')
    def add_probe(name):
        path=folder/(name+'.npz'); sim.checkpoint(path)
        write(path.with_suffix('.live.json'),fingerprint(sim)); pending.append(path); names.add(name)
    def save_small():
        write(folder/'history.json',history)
        write(folder/'events.json',sim.regulatory.events[first_events:])
        write(folder/'mechanical-events.json',sim.event_audits[first_mechanical:])
        write(folder/'cue-events.json',sim.cue_events)
    try:
        add_probe('initial')
        for k in range(steps+1):
            if k: sim.step()
            quality=sim.audit(); maximum=max(maximum,quality['max_volume_error']); minimum=min(minimum,quality['min_radius'])
            if quality['dilution_amount_error']>2e-14 or abs(float(sim.target.sum())/sim.host.initial_volume-1)>2e-14:
                raise FloatingPointError('Inherited mechanics/amount conservation failed')
            while count<len(sim.event_audits):
                event_gate(sim.event_audits[count]); e=sim.regulatory.events[count]
                for side in ('before','after'):
                    substep=max(substep,float(abs(np.log(np.array(e['paths']['1'][side])/np.array(e['paths']['2'][side]))).max()))
                count+=1
            if substep>=lim['chemistry_substep_log']: raise FloatingPointError('Birth chemistry substep gate failed')
            visited.add(len(sim.ids))
            if job['mode']=='division' and sim.host.divisions and 'active' not in names: add_probe('active')
            if 'prewithdraw' not in names and sim.time>=c['withdrawal']-4*sim.config.dt-1e-12: add_probe('prewithdraw')
            if job['mode']=='division' and sim.time>=c['cleavage_deadline'] and count-first_events!=32:
                raise FloatingPointError('Registered cleavage deadline missed; no extension')
            if k%every==0:
                row=observe(sim,c['chemistry']); row['cue']=sim.regulatory.summary(); history.append(row)
                substep=max(substep,float(abs(np.log(np.array(row['paths']['1']['concentrations'])/
                                                   np.array(row['paths']['2']['concentrations']))).max()))
                if substep>=lim['chemistry_substep_log']: raise FloatingPointError('Chemical substep gate failed')
            if k and k%checkpoint_every==0 and k!=steps: sim.checkpoint(folder/'latest.npz')
            elapsed=time.monotonic()-start
            if elapsed-last>=30 or k==steps:
                progress=dict(state='gpu_running',job=key,time=sim.time,origin=c['origin'],end=c['end'],
                    cells=len(sim.ids),completed_new_divisions=count-first_events,active_divisions=len(sim.host.divisions),
                    step=k,total_steps=steps,seconds=elapsed,updated_utc=now(),
                    gpu_allocated=torch.cuda.memory_allocated(),gpu_peak=torch.cuda.max_memory_allocated())
                write(folder/'progress.json',progress);write(root/'status.json',progress);save_small()
                print(json.dumps(progress),flush=True);last=elapsed
        expected_births=32 if job['mode']=='division' else 0
        if count-first_events!=expected_births or len(sim.ids)!=32+expected_births or sim.host.divisions:
            raise FloatingPointError('Incomplete registered generation')
        if sorted(visited)!=(list(range(32,65)) if expected_births else [32]):
            raise FloatingPointError('Registered cell-count progression incomplete')
        if len(history)!=81: raise ValueError('Incomplete observation grid')
        add_probe('final');save_native_window(folder,sim,c['origin']);save_small()
        np.savez_compressed(folder/'endpoint-occupied.npz',occupied=sim.occupied.cpu().numpy())
        write(folder/'lineage.json',sim.host.lineage)
        checks=dict(substep=substep<lim['chemistry_substep_log'],budget=r.max_budget_error<lim['budget'],
            event=r.max_event_error<lim['event_budget'],birth=r.max_birth_log<lim['birth_log'],
            event_volume=r.max_volume_adjustment<lim['event_volume_adjustment'],
            volume=maximum<.05,radius=minimum>=4.,generation=True,observations=True)
        result=dict(job=job,passed=all(checks.values()),checks=checks,substep_log=substep,
            max_volume_error=maximum,min_radius=minimum,visited_counts=sorted(visited),
            required_probes=sorted(names),cue=r.summary(),seconds=time.monotonic()-start)
        del r,sim;sim=None;gc.collect();torch.cuda.empty_cache()
        write(folder/'progress.json',dict(state='checkpoint_validation',job=key,time=c['end'],updated_utc=now()))
        result['probes']=[probe(path,folder/(path.stem+'-validation'),original=True) for path in pending]
        result['passed'] &= all(x['passed'] for x in result['probes'])
        files=['history.json','events.json','mechanical-events.json','cue-events.json','lineage.json',
               'native-geometry.npz','initial-reference.json','endpoint-occupied.npz']
        files += [str(f.relative_to(folder)) for f in folder.rglob('*') if f.is_file() and
                  (f.suffix=='.npz' or f.name.endswith('.live.json') or f.name=='probe.json')]
        result['files']={name:sha(folder/name) for name in sorted(set(files))}
        write(folder/'result.json',result)
        if not result['passed']: raise FloatingPointError('Online or checkpoint gates failed')
    except Exception:
        write(folder/'failure.json',dict(error=traceback.format_exc(),time=c['end'] if sim is None else sim.time,updated_utc=now()))
        if sim is not None: save_small()
        raise


def run(root):
    root=Path(root); lock=(root/'coordinator.lock').open('w');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    p=read(root/'protocol.json'); verify(p);c=p['config']; begin=time.monotonic()
    env=dict(os.environ,CUDA_VISIBLE_DEVICES=c['gpu_uuid'],OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',
             MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',PYTHONPATH=str(REPO))
    try:
        write(root/'status.json',dict(state='frozen_screen',updated_utc=now()))
        subprocess.run([sys.executable,str(HERE/'frozen_screen.py'),'--root',str(root)],env=env,check=True)
        write(root/'status.json',dict(state='gpu_preflight',updated_utc=now()))
        subprocess.run([sys.executable,str(HERE/'gpu_probe.py'),'--root',str(root)],env=env,check=True)
        refs=[]
        with ThreadPoolExecutor(max_workers=c['reference_workers']) as pool:
            for job in p['jobs']:
                for future in refs:
                    if future.done(): future.result()
                verify(p)
                subprocess.run([sys.executable,__file__,'gpu','--root',str(root),'--key',job['key']],env=env,check=True)
                for variant in ('Radau_original','BDF_original','Radau_tighter','BDF_tighter'):
                    refs.append(pool.submit(subprocess.run,[sys.executable,str(HERE/'reference_worker.py'),
                        '--root',str(root),'--job',job['key'],'--variant',variant],env=env,check=True))
            write(root/'status.json',dict(state='independent_references',updated_utc=now()))
            for future in refs: future.result()
        verify(p)
        from final_review import review
        result=review(root)
        write(root/'status.json',dict(state='complete',passed=result['numerical_accepted'],seconds=time.monotonic()-begin,updated_utc=now()))
    except Exception:
        write(root/'failure.json',dict(error=traceback.format_exc(),seconds=time.monotonic()-begin,updated_utc=now()))
        write(root/'status.json',dict(state='failed',updated_utc=now()))
        raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run','gpu'])
    parser.add_argument('--root',type=Path);parser.add_argument('--key');args=parser.parse_args()
    if args.action=='prepare': print(prepare())
    elif args.action=='run': run(args.root)
    else: gpu_worker(args.root,args.key)
