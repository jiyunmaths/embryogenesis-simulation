"""Configuration-driven full-network time courses and frozen spectra.

Uses the shared chemistry/Network implementation; geometry adapters supply
operators and declared starting states. No mechanics or GPU import is needed.
"""
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime,timezone
import json
import multiprocessing
from pathlib import Path
import shutil
import time

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import linear_sum_assignment

from .contact_exchange import recover_geometry,reference_length,contact_law
from .frozen_network import Network
from .frozen_assays import digest,write


def spectrum(transport,config):
    delta=transport.delta.toarray();v=transport.volumes;n=len(v)
    symmetric=transport.symmetric.toarray();lam=np.linalg.eigvalsh(symmetric)
    beta,da,db=config['beta'],config['da'],config['db']
    modes=np.array([np.linalg.eigvals([[1-da*l,-1],[2*beta,-beta-db*l]]) for l in lam])
    model=Network(delta,v,beta=beta,da=da,db=db)
    full=np.linalg.eigvals(model.jacobian(np.ones(2*n),0.))
    a,b=linear_sum_assignment(abs(full[:,None]-modes.ravel()[None,:]))
    error=float(abs(full[a]-modes.ravel()[b]).max())
    scale=max(1.,np.linalg.norm(delta))
    if (np.max(abs(delta.sum(1)))>1e-9*scale or np.max(abs(v@delta))>1e-9*scale or
            np.max(abs(symmetric-symmetric.T))>1e-9*scale or error>1e-9*scale or lam[0]<-1e-9*scale):
        raise ValueError('Graph or dispersion invariant failed')
    growth=modes.real.max(1)
    return dict(eigenvalues=lam.tolist(),mode_growth=growth.tolist(),max_growth=float(growth.max()),
                growing_modes=int(np.sum((growth>1e-10)&(lam>1e-10))),dispersion_error=error,
                trace=float(-np.trace(delta)),conductance_sum=float(transport.conductance.sum()/2))


def uniform_probe(ids,volumes,amplitude):
    ids=np.asarray(ids,float);v=np.asarray(volumes,float)
    u=np.exp(amplitude*np.sin((ids[None,:]+1)*np.sqrt(2)+np.array([0.,1.])[...,None]))
    return u*v.sum()/(u@v)[:,None]


def trajectory_outcomes(times,states,config):
    n=states.shape[1]//2
    contrast=np.std(np.log(states[:,:n]),axis=1)
    duration=config['duration'];window=config['sustained_window']
    needed=int(round(window/config['sample_interval']))+1
    late=times>=duration-window-1e-9
    rows=[]
    for threshold in config['thresholds']:
        above=contrast>threshold
        runs=np.convolve(above.astype(int),np.ones(needed,dtype=int),mode='valid')
        found=np.flatnonzero(runs==needed)
        rows.append(dict(threshold=threshold,first_sustained_onset=float(times[found[0]]) if len(found) else None,
                         sustained=bool(len(found)),late_persistent=bool(np.all(above[late]))))
    return dict(thresholds=rows,final_contrast=float(contrast[-1]),late_min_contrast=float(contrast[late].min()),
                contrast_at_60=float(contrast[np.argmin(abs(times-60))]) if duration>=60 else None)


def endpoint(model,state):
    measured=model.measurements(state,0.)
    uniform_distance=float(abs(np.log(state)).max())
    settled=measured['residual']<1e-6 and measured['growth']<-1e-8
    label='unresolved'
    if settled:label='uniform' if uniform_distance<1e-4 else 'pattern' if measured['log_contrast']>.1 else 'intermediate'
    return dict(**measured,settled=bool(settled),stationary_label=label,uniform_max_log=uniform_distance)


def same_outcomes(a,b,onset_limit):
    if len(a['thresholds'])!=len(b['thresholds']):return False
    for x,y in zip(a['thresholds'],b['thresholds']):
        if any(x[k]!=y[k] for k in ['threshold','sustained','late_persistent']):return False
        left,right=x['first_sustained_onset'],y['first_sustained_onset']
        if (left is None)!=(right is None):return False
        if left is not None and abs(left-right)>onset_limit:return False
    return True


def worker(task):
    folder,job,config=task;folder=Path(folder);folder.mkdir()
    start=time.monotonic();v=np.array(job['volumes']);d=np.array(job['delta'])
    initial=np.asarray(job['initial'],float).ravel()
    model=Network(d,v,beta=config['beta'],da=config['da'],db=config['db'])
    times=np.linspace(0,config['duration'],int(round(config['duration']/config['sample_interval']))+1)
    paths={};outcomes={};endpoints={};evaluations={}
    for method in ['Radau','BDF']:
        solution=solve_ivp(lambda t,y:model.rhs(y,0.),(0,config['duration']),initial,
            jac=lambda t,y:model.jacobian(y,0.),t_eval=times,method=method,rtol=config['rtol'],atol=config['atol'])
        if not solution.success or not np.isfinite(solution.y).all() or np.any(solution.y<=0):
            raise RuntimeError('Invalid chemical path: '+solution.message)
        paths[method]=solution.y.T;outcomes[method]=trajectory_outcomes(times,paths[method],config)
        endpoints[method]=endpoint(model,paths[method][-1]);evaluations[method]=solution.nfev
    error=float(abs(np.log(paths['Radau']/paths['BDF'])).max())
    passed=error<config['limits']['solver_log'] and same_outcomes(outcomes['Radau'],outcomes['BDF'],config['limits']['solver_onset'])
    np.savez_compressed(folder/'paths.npz',times=times,initial=initial,**paths)
    result=dict(key=job['key'],source=job['source'],history=job['history'],branch=job['branch'],clock=job['clock'],
                age=job['age'],law=job['law'],start=job['start'],outcomes=outcomes,endpoints=endpoints,
                solver_log_error=error,numerically_passed=bool(passed),evaluations=evaluations,
                seconds=time.monotonic()-start,paths_sha256=digest(folder/'paths.npz'))
    write(folder/'result.json',result)
    return dict(key=job['key'],folder=str(folder),result_sha256=digest(folder/'result.json'),
                solver_log_error=error,numerically_passed=bool(passed))


def prepare(config_path,root):
    """Adapter for already accepted fresh histories; reads only compact JSON."""
    root=Path(root).resolve();config=json.loads(Path(config_path).read_text())
    if root.exists():raise FileExistsError(root)
    if config['rho']!=0 or config['kappa']!=0:raise ValueError('This transport design fixes historical kinetics')
    input_pins={};source_pins={};pins={};snapshots=[]
    for stage,date in [('formation','13'),('maintenance','14')]:
        review=Path(f'archive/study-reviews/2026-10-{date}-fresh-zygote-{stage}/independent_review.json').resolve()
        accepted=json.loads(review.read_text())
        if not accepted[f'scoped_{stage}_timestep_accepted']:raise ValueError('Accepted histories required')
        input_pins[str(review)]=digest(review)
        pins[stage]={str(Path(k).resolve()):v for k,v in accepted['original_files_sha256'].items()}
    for h in config['histories']:
        for branch in config['branches']:
            for clock in config['clocks']:
                source=f'h{h}_{branch}_{clock}';rows={}
                for stage in ['formation','maintenance']:
                    path=(Path('output/studies')/f'fresh-zygote-{stage}'/source/'gpu-history.json').resolve()
                    expected=pins[stage][str(path)]
                    if digest(path)!=expected:raise ValueError('Changed source history '+str(path))
                    input_pins[str(path)]=expected;rows[stage]=json.loads(path.read_text())
                for k in ['time','ids','parents','chemistry','delta','volumes','centers']:
                    if rows['formation'][-1][k]!=rows['maintenance'][0][k]:raise ValueError('Inherited boundary mismatch')
                for age in config['spectrum_times']:
                    choices=[r for r in rows['formation' if age<=78 else 'maintenance'] if abs(r['time']-age)<1e-9]
                    if len(choices)!=1:raise ValueError('Missing unique registered snapshot')
                    row=choices[0]
                    if len(row['ids'])!=16 or len(set(row['ids']))!=16 or row['dividing_ids']:raise ValueError('Wrong cell state')
                    if age==18 and np.std(np.log(row['chemistry'][0]))>=.05:raise ValueError('Pre-pattern state required')
                    geometry=recover_geometry(row['delta'],row['volumes'],row['centers'])
                    snapshots.append(dict(source=source,history=h,branch=branch,clock=clock,age=age,row=row,geometry=geometry))
    references=[s['geometry'] for s in snapshots if s['branch']=='off' and s['clock']=='fine' and s['age']==18]
    length=reference_length(references)
    reference_old=sum(-np.trace(contact_law(g,'distance',length).delta.toarray()) for g in references)
    reference_new=sum(-np.trace(contact_law(g,'membrane',length).delta.toarray()) for g in references)
    if abs(reference_new/reference_old-1)>1e-12:raise ValueError('Reference timescale mismatch')
    graphs=[];jobs=[];compact=[]
    for s in snapshots:
        compact.append({k:v for k,v in s.items() if k!='geometry'})
        for law in config['laws']:
            transport=contact_law(s['geometry'],law,length)
            if not np.array_equal(transport.conductance.toarray()>0,s['geometry']['conductance']>0):raise ValueError('Changed contact support')
            graph=dict(source=s['source'],history=s['history'],branch=s['branch'],clock=s['clock'],age=s['age'],law=law,
                       volumes=transport.volumes.tolist(),delta=transport.delta.toarray().tolist(),**spectrum(transport,config))
            graphs.append(graph)
            if s['age'] not in config['integration_times']:continue
            for start in config['starts']:
                initial=np.array(s['row']['chemistry'],float) if start=='inherited' else uniform_probe(s['row']['ids'],transport.volumes,config['perturbation'])
                key=f"{s['source']}_t{int(s['age'])}_{law}_{start}"
                jobs.append(dict(key=key,**{k:graph[k] for k in ['source','history','branch','clock','age','law','volumes','delta']},
                                 start=start,initial=initial.tolist(),ids=s['row']['ids']))
    files=[Path(__file__),Path('embryo/contact_exchange.py'),Path('embryo/frozen_assays.py'),Path('embryo/frozen_network.py'),
           Path('embryo/kinetics.py'),Path('embryo/continuation.py'),Path('embryo/transport.py'),Path('embryo/signaling.py'),
           Path('tests/test_network_assays.py'),Path(config['design']),Path(config_path)]
    source_pins={str(p.resolve()):digest(p) for p in files}
    protocol=dict(created_utc=datetime.now(timezone.utc).isoformat(),config=config,source_sha256=source_pins,
                  input_sha256=input_pins,reference_length=length,reference_trace_distance=float(reference_old),
                  reference_trace_membrane=float(reference_new),permeability_a=config['da']/length,permeability_b=config['db']/length,
                  independent_histories=3,new_histories=0,jobs=jobs)
    root.mkdir(parents=True);(root/'source_snapshot').mkdir()
    for f in files:shutil.copy2(f,root/'source_snapshot'/f.name)
    write(root/'snapshots.json',compact);write(root/'spectra.json',graphs)
    protocol.update(snapshots_sha256=digest(root/'snapshots.json'),spectra_sha256=digest(root/'spectra.json'))
    write(root/'protocol.json',protocol)
    write(root/'status.json',dict(state='prepared',completed=0,total=len(jobs),protocol_sha256=digest(root/'protocol.json')))
    print(f'Prepared {len(jobs)} logical trajectories, {len(graphs)} spectra, fixed reference length {length:.9g}',flush=True)


def verify(root,protocol,inputs=False):
    for path,sha in protocol['source_sha256'].items():
        if digest(path)!=sha:raise ValueError('Changed source '+path)
    for name in ['snapshots','spectra']:
        if digest(root/(name+'.json'))!=protocol[name+'_sha256']:raise ValueError('Changed compact input '+name)
    if inputs:
        for path,sha in protocol['input_sha256'].items():
            if digest(path)!=sha:raise ValueError('Changed source history '+path)


def run(root):
    root=Path(root);p=json.loads((root/'protocol.json').read_text());status=json.loads((root/'status.json').read_text())
    if status['state']!='prepared' or status['protocol_sha256']!=digest(root/'protocol.json'):raise ValueError('Unrun registered protocol required')
    verify(root,p);start=time.monotonic();completed=[]
    write(root/'status.json',dict(state='running',completed=0,total=len(p['jobs'])))
    try:
        tasks=[(str(root/j['key']),j,p['config']) for j in p['jobs']]
        with ProcessPoolExecutor(p['config']['workers'],mp_context=multiprocessing.get_context('spawn')) as pool:
            for result in pool.map(worker,tasks):
                completed.append(result)
                write(root/'status.json',dict(state='running',completed=len(completed),total=len(tasks),seconds=time.monotonic()-start))
                if len(completed)%16==0:print(f'Completed {len(completed)}/{len(tasks)} ({time.monotonic()-start:.1f}s)',flush=True)
        verify(root,p,inputs=True)
        pairs=[];lookup={r['key']:r for r in completed};spectra=json.loads((root/'spectra.json').read_text())
        for j in p['jobs']:
            if j['clock']!='coarse':continue
            other=j['key'].replace('_coarse_','_fine_');a=lookup[j['key']];b=lookup[other]
            with np.load(Path(a['folder'])/'paths.npz') as aa,np.load(Path(b['folder'])/'paths.npz') as bb:
                error=float(abs(np.log(aa['Radau']/bb['Radau'])).max())
            ra=json.loads((Path(a['folder'])/'result.json').read_text());rb=json.loads((Path(b['folder'])/'result.json').read_text())
            same=same_outcomes(ra['outcomes']['Radau'],rb['outcomes']['Radau'],p['config']['limits']['clock_onset'])
            pairs.append(dict(key=j['key'],log_error=error,outcomes_agree=same,passed=bool(same and error<p['config']['limits']['clock_log'])))
        spectral_pairs=[]
        for a in spectra:
            if a['clock']!='coarse':continue
            b=next(b for b in spectra if b['clock']=='fine' and all(b[k]==a[k] for k in ['history','branch','age','law']))
            error=float(np.linalg.norm(np.array(a['eigenvalues'])-b['eigenvalues'])/np.linalg.norm(b['eigenvalues']))
            spectral_pairs.append(dict(history=a['history'],branch=a['branch'],age=a['age'],law=a['law'],relative_error=error,passed=error<p['config']['limits']['clock_spectrum']))
        gates=dict(solver_agreement=all(x['numerically_passed'] for x in completed),source_clock_agreement=all(x['passed'] for x in pairs),
                   spectral_clock_agreement=all(x['passed'] for x in spectral_pairs))
        write(root/'summary.json',dict(results=completed,clock_pairs=pairs,spectral_pairs=spectral_pairs,gates=gates,
            passed=all(gates.values()),seconds=time.monotonic()-start,protocol_sha256=digest(root/'protocol.json')))
        write(root/'status.json',dict(state='completed_pending_review',completed=len(completed),passed=all(gates.values()),seconds=time.monotonic()-start))
        print('Completed',gates,flush=True)
    except Exception as error:
        write(root/'status.json',dict(state='stopped',completed=len(completed),error=repr(error)))
        raise
