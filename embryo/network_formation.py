"""Bounded theoretical formation assay on a fixed regular contact network.

Model activities are the readout. No experimental outcome or fluorescence map
is fitted. Existing production mechanics and developmental backends are unused.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
import hashlib
import json
import multiprocessing
import os
from pathlib import Path
import shutil
import time

import numpy as np
from scipy.integrate import solve_ivp

from .spatial_ligand import SpatialLigandCircuit
from .tristable import TristableCircuit


REPO = Path(__file__).resolve().parents[1]
PROTOCOL = REPO/'docs/regulatory_network_formation_protocol.json'


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    return json.loads(Path(path).read_text())


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_new(path, value):
    with Path(path).open('x') as f:
        json.dump(value, f, indent=2, allow_nan=False)
        f.write('\n')


class MeanLigandCircuit:
    """n source circuits reading one dynamic finite pool of total capacity n."""
    def __init__(self, parameters, ligand, n, initial_signal):
        self.n = int(n)
        require(self.n == n and self.n > 0, 'Positive integral cell count required')
        self.cell = TristableCircuit(parameters, 1.)
        # Reuse the checked coefficient and physical-bound validation.
        self.reference = SpatialLigandCircuit(parameters, ligand, [1.], 1,
            initial_ligand_amounts=[initial_signal])
        self.ligand = self.reference.ligand_parameters
        self.n_variables = 4*self.n+1
        self.upper_bounds = np.r_[np.tile(self.cell.upper_bounds,self.n), self.reference.signal_upper_bound]

    def production(self, state):
        N = np.asarray(state)[:4*self.n].reshape(self.n,4)[:,1]
        p = self.ligand
        return p['basal']+p['vsf']*N**p['z']/(p['Kaf']**p['z']+N**p['z'])

    def production_slope(self, N):
        p = self.ligand
        return p['vsf']*p['z']*p['Kaf']**p['z']*N**(p['z']-1)/(p['Kaf']**p['z']+N**p['z'])**2

    def rhs(self, t, state):
        y = np.asarray(state)
        require(y.shape == (self.n_variables,), 'Invalid physical state shape')
        cells = y[:4*self.n].reshape(self.n,4)
        return np.r_[np.asarray([self.cell.rhs(x,y[-1]) for x in cells]).ravel(),
                     np.mean(self.production(y))-self.ligand['kdf']*y[-1]]

    def jacobian(self, t, state):
        y = np.asarray(state)
        J = np.zeros((self.n_variables,self.n_variables),dtype=np.result_type(y,float))
        for i in range(self.n):
            x=y[4*i:4*i+4]
            J[4*i:4*i+4,4*i:4*i+4]=self.cell.jacobian(x,y[-1])
            J[4*i:4*i+4,-1]=self.cell.signal_derivative(x,y[-1])
            J[-1,4*i+1]=self.production_slope(x[1])/self.n
        J[-1,-1]=-self.ligand['kdf']
        return J

    def augmented_rhs(self,t,state):
        y=np.asarray(state)
        physical=y[:self.n_variables]
        return np.r_[self.rhs(t,physical),np.sum(self.production(physical)),
                     self.n*self.ligand['kdf']*physical[-1]]

    def augmented_jacobian(self,t,state):
        y=np.asarray(state)
        J=np.zeros((self.n_variables+2,self.n_variables+2),dtype=np.result_type(y,float))
        J[:self.n_variables,:self.n_variables]=self.jacobian(t,y[:self.n_variables])
        J[-2,np.arange(self.n)*4+1]=self.production_slope(y[:4*self.n].reshape(self.n,4)[:,1])
        J[-1,self.n_variables-1]=self.n*self.ligand['kdf']
        return J


def ring(n, conductance):
    require(n >= 4 and conductance > 0, 'A ring needs n>=4 and positive conductance')
    g=np.zeros((n,n))
    for i in range(n):
        g[i,(i+1)%n]=g[(i+1)%n,i]=conductance
    return g


def profile(name,n):
    require(name in ('uniform','low_plus','low_minus','alternating_plus','alternating_minus','broad_plus','broad_minus'),
            'Unknown initial profile')
    if name == 'uniform':
        return np.zeros(n)
    sign=1 if name.endswith('_plus') else -1
    if name.startswith('low_'):
        first=np.cos(2*np.pi*np.arange(n//2)/n)
        v=np.r_[first,-first]
    elif name.startswith('alternating_'):
        v=(-1.)**np.arange(n)
    elif name.startswith('broad_'):
        v=np.full(n,-1/(n-1));v[0]=1.
    else:
        raise ValueError('Unknown initial profile')
    return sign*v


def make_model(cfg,context,n=None):
    n=cfg['cells'] if n is None else n
    if context=='local':
        return SpatialLigandCircuit(cfg['parameters'],cfg['ligand_parameters'],np.ones(n),n,
            initial_ligand_amounts=np.full(n,cfg['initial_ligand_concentration']))
    require(context=='well_mixed','Unknown context')
    return MeanLigandCircuit(cfg['parameters'],cfg['ligand_parameters'],n,cfg['initial_ligand_concentration'])


def initial(cfg,context,name,n=None):
    n=cfg['cells'] if n is None else n
    cells=np.tile(cfg['initial_cell'],(n,1)).astype(float)
    if n>1:
        cells[:,2] *= 1+cfg['epsilon']*profile(name,n)
    signal=np.full(n if context=='local' else 1,cfg['initial_ligand_concentration'])
    return np.r_[cells.ravel(),signal,0.,0.]


def mode_matrix(reference,state,kind,lam=0.,normalized=True):
    x,F=np.asarray(state)[:4],state[4]
    A=reference.cell.jacobian(x,F)
    if kind=='transverse':
        B=A
        scale=reference.cell.upper_bounds
    else:
        require(kind=='local','Unknown variational block')
        B=np.zeros((5,5),dtype=np.result_type(state,float))
        B[:4,:4]=A
        B[:4,4]=reference.cell.signal_derivative(x,F)
        B[4,1]=reference.production_slope(x[1])
        B[4,4]=-reference.ligand['kdf']-lam
        scale=reference.upper_bounds
    return B/scale[:,None]*scale[None,:] if normalized else B


def jobs(cfg):
    result=[]
    for variant in cfg['variants']:
        result.append(dict(key=f'uniform-{variant}',kind='uniform',variant=variant))
        for m in range(cfg['cells']//2+1):
            result.append(dict(key=f'mode-{m}-{variant}',kind='variational',mode=m,variant=variant))
        result.append(dict(key=f'transverse-{variant}',kind='variational',mode='transverse',variant=variant))
        for context in cfg['contexts']:
            for name in cfg['initial_profiles']:
                result.append(dict(key=f'{context}-{name}-{variant}',kind='nonlinear',context=context,profile=name,variant=variant))
    require(len(result)==cfg['execution']['maximum_total_integrations']==100,'Changed integration budget')
    return result


def solve_job(task,cfg,root):
    started=time.perf_counter()
    variant=cfg['variants'][task['variant']]
    times=np.linspace(0,cfg['duration'],cfg['samples'])
    if task['kind']=='variational':
        model=make_model(cfg,'well_mixed',1)
        kind='transverse' if task['mode']=='transverse' else 'local'
        lam=0. if kind=='transverse' else 2*cfg['edge_conductance']*(1-np.cos(2*np.pi*task['mode']/cfg['cells']))
        d=4 if kind=='transverse' else 5
        y0=np.r_[cfg['initial_cell'],cfg['initial_ligand_concentration'],np.eye(d).ravel()]
        def fun(t,y):
            B=mode_matrix(model,y[:5],kind,lam)
            return np.r_[model.rhs(t,y[:5]),(B@y[5:].reshape(d,d)).ravel()]
        jac=None
    else:
        context=task.get('context','well_mixed')
        model=make_model(cfg,context,1 if task['kind']=='uniform' else None)
        y0=initial(cfg,context,task.get('profile','uniform'),1 if task['kind']=='uniform' else None)
        if context=='local':
            g=ring(cfg['cells'],cfg['edge_conductance'])
            fun=lambda t,y:model.augmented_rhs(t,y,g)
            jac=lambda t,y:model.augmented_jacobian(t,y,g)
        else:
            fun,jac=model.augmented_rhs,model.augmented_jacobian
    sol=solve_ivp(fun,(0.,cfg['duration']),y0,method=variant['method'],rtol=variant['rtol'],
                  atol=variant['atol'],max_step=cfg['max_step'],jac=jac,dense_output=True)
    require(sol.success and sol.t[-1]==cfg['duration'],task['key']+': integration failed: '+sol.message)
    sampled=sol.sol(times).T
    require(np.isfinite(sampled).all() and np.isfinite(sol.y).all(),task['key']+': nonfinite trajectory')
    path=Path(root)/'cases'/f"{task['key']}.npz"
    require(not path.exists(),'Preserve existing case')
    np.savez_compressed(path,times=times,state=sampled,internal_times=sol.t,internal_state=sol.y.T,initial=y0)
    record=dict(task,success=True,seconds=time.perf_counter()-started,nfev=sol.nfev,njev=sol.njev,nlu=sol.nlu,
                internal_states=len(sol.t),path=str(path),sha256=digest(path))
    write_new(path.with_suffix('.json'),record)
    return record


def case(root,key):
    with np.load(Path(root)/'cases'/f'{key}.npz',allow_pickle=False) as data:
        return {k:data[k] for k in data.files}


def cell_fields(states,context,n):
    y=np.asarray(states)
    x=y[...,:4*n].reshape(*y.shape[:-1],n,4)
    f=y[...,4*n:4*n+n] if context=='local' else np.repeat(y[...,4*n:4*n+1],n,axis=-1)
    return np.concatenate((x,f[...,None]),axis=-1)


def contrast(states,context,cfg,scales,times):
    n=cfg['cells'];x=cell_fields(states,context,n)[...,:4]
    z=x/scales[:4]
    ranges=np.ptp(z[...,:2],axis=1)
    sd=np.std(z[...,:2],axis=1)
    centered=z[...,:2]-z[...,:2].mean(axis=1,keepdims=True)
    covariance=np.mean(centered[...,0]*centered[...,1],axis=1)
    late=times>=cfg['duration']-cfg['late_window']
    formed=bool(np.all(ranges[late]>cfg['limits']['opposing_range']) and np.all(covariance[late]<0))
    return dict(sustained_opposing_contrast=formed,final_ranges=ranges[-1].tolist(),
        peak_ranges=ranges.max(axis=0).tolist(),late_minimum_ranges=ranges[late].min(axis=0).tolist(),
        final_sd=sd[-1].tolist(),late_maximum_covariance=float(covariance[late].max()))


def linear_prediction(root,cfg,context,name,variant,reference):
    n=cfg['cells'];R0=cfg['initial_cell'][2]
    seed=cfg['epsilon']*R0/reference.cell.upper_bounds[2]*profile(name,n)
    if context=='well_mixed':
        q=case(root,f'transverse-{variant}')['state'][:,5:].reshape(cfg['samples'],4,4)
        fields=np.zeros((cfg['samples'],n,5))
        fields[...,:4]=q[:,None,:,2]*seed[None,:,None]
        return fields
    coefficients=np.fft.fft(seed)
    modes=[]
    for k in range(n):
        m=min(k,n-k)
        q=case(root,f'mode-{m}-{variant}')['state'][:,5:].reshape(cfg['samples'],5,5)
        modes.append(q[:,:,2]*coefficients[k])
    return np.fft.ifft(np.stack(modes,axis=1),axis=1).real


def summarize(root,cfg,records):
    primary=cfg['primary_variant'];limits=cfg['limits'];n=cfg['cells']
    reference=make_model(cfg,'well_mixed',1)
    scales=reference.upper_bounds
    checks=[]
    def check(name,value,limit):
        checks.append(dict(name=name,value=float(value),limit=limit,passed=bool(np.isfinite(value) and value<=limit)))
    outcomes=[];growth=[]
    for task in jobs(cfg):
        data=case(root,task['key']);y=data['state'];internal=data['internal_state']
        if task['kind']=='variational':
            d=4 if task['mode']=='transverse' else 5
            physical=internal[:,:5]
            check(task['key']+':box',max(0.,float(np.max(-physical/scales)),float(np.max(physical/scales-1))),limits['physical_box'])
            q=y[:,5:].reshape(len(y),d,d)
            gain=np.linalg.svd(q,compute_uv=False)[:,0]
            lam=0 if d==4 else 2*cfg['edge_conductance']*(1-np.cos(2*np.pi*task['mode']/n))
            frozen=np.array([np.linalg.eigvals(mode_matrix(reference,x,'transverse' if d==4 else 'local',lam)).real.max() for x in y[:,:5]])
            if task['variant']==primary:
                growth.append(dict(mode=task['mode'],laplacian_eigenvalue=None if d==4 else float(lam),
                    maximum_gain=float(gain.max()),peak_time=float(data['times'][np.argmax(gain)]),
                    final_gain=float(gain[-1]),peak_frozen_growth=float(frozen.max()),endpoint_frozen_growth=float(frozen[-1]),
                    uniform_endpoint_scaled_rhs=float(np.max(abs(reference.rhs(0,y[-1,:5]))/scales))))
            base=case(root,f'uniform-{task["variant"]}')['state'][:,:5]
            check(task['key']+':common-trajectory',np.max(abs(y[:,:5]-base)/scales),limits['uniform_reference'])
            if task['variant']!=primary:
                pkey=task['key'].rsplit('-'+task['variant'],1)[0]+'-'+primary
                other=case(root,pkey)['state'][:,5:].reshape(len(y),d,d)
                check(task['key']+':propagator',np.max(abs(q-other))/max(1.,float(np.max(abs(other)))),limits['propagator_relative'])
            continue
        count=1 if task['kind']=='uniform' else n
        context=task.get('context','well_mixed')
        model=make_model(cfg,context,count);size=model.n_variables
        check(task['key']+':box',max(0.,float(np.max(-internal[:,:size]/model.upper_bounds)),
            float(np.max(internal[:,:size]/model.upper_bounds-1))),limits['physical_box'])
        amounts=internal[:,4*count:4*count+count].sum(axis=1) if context=='local' else count*internal[:,4*count]
        origin=count*cfg['initial_ligand_concentration']
        P,D=internal[:,-2],internal[:,-1]
        budget=np.abs(amounts-origin-P+D)/np.maximum.reduce([np.full(len(P),origin),abs(P),abs(D),np.full(len(P),1e-12)])
        check(task['key']+':budget',budget.max(),limits['budget'])
        if task['variant']!=primary:
            pkey=task['key'].rsplit('-'+task['variant'],1)[0]+'-'+primary
            other=case(root,pkey)['state'][:,:size]
            check(task['key']+':path',np.max(abs(y[:,:size]-other)/model.upper_bounds),limits['normalized_path'])
            eligible=(y[:,:size]>limits['log_floor']*model.upper_bounds)&(other>limits['log_floor']*model.upper_bounds)
            check(task['key']+':positive-log',np.max(abs(np.log(y[:,:size][eligible])-np.log(other[eligible])),initial=0.),limits['positive_log_path'])
        if task['kind']=='nonlinear':
            if task['variant']==primary:
                outcomes.append(dict(context=context,profile=task['profile'],**contrast(y,context,cfg,scales,data['times'])))
            if task['profile']=='uniform':
                fields=cell_fields(y,context,n)
                check(task['key']+':uniformity',np.max(np.ptp(fields/scales,axis=1)),limits['uniformity'])
                base=case(root,f'uniform-{task["variant"]}')['state'][:,:5]
                check(task['key']+':common-trajectory',np.max(abs(fields-base[:,None,:])/scales),limits['uniform_reference'])
    linear=[]
    for context in cfg['contexts']:
        for variant in cfg['variants']:
            for name in ('low','alternating','broad'):
                plus=case(root,f'{context}-{name}_plus-{variant}')['state']
                minus=case(root,f'{context}-{name}_minus-{variant}')['state']
                pfields=cell_fields(plus,context,n);mfields=cell_fields(minus,context,n)
                prediction=linear_prediction(root,cfg,context,name+'_plus',variant,reference)
                actual=(pfields-mfields)/(2*scales)
                size=np.max(abs(prediction),axis=(1,2));over=np.flatnonzero(size>limits['linear_response_cutoff'])
                end=int(over[0]) if len(over) else len(size)
                initial_size=cfg['epsilon']*cfg['initial_cell'][2]/scales[2]
                error=np.max(abs(actual[:end]-prediction[:end]),axis=(1,2))/np.maximum(initial_size,size[:end])
                value=float(error.max(initial=0.))
                check(f'{context}-{name}-{variant}:linear-response',value,limits['linear_response_relative'])
                linear.append(dict(context=context,profile=name,variant=variant,eligible_samples=end,maximum_error=value))
                if name!='broad':
                    shift=n//2 if name=='low' else 1
                    check(f'{context}-{name}-{variant}:rotation',np.max(abs(np.roll(pfields,shift,axis=1)-mfields)/scales),limits['rotation'])
    return dict(complete=True,numerical_checks_passed=all(c['passed'] for c in checks),
        checks=checks,failed_checks=[c for c in checks if not c['passed']],outcomes=outcomes,
        growth=growth,linear_response=linear,integrations=len(records),root_calls=0,fits=0,
        experimental_comparison_performed=False,new_developmental_histories=0,
        late_outcomes_opened=False,reserved_reporter_outcomes_opened=False,
        limits='One theoretical graph and transport setting; finite-window contrast is not biological identity or asymptotic commitment.')


def run(root):
    cfg=read(PROTOCOL);root=Path(root)
    require(not root.exists(),'Preserve existing output')
    require(cfg['version']=='regulatory-network-formation-v1' and cfg['cells']==16,'Unexpected design')
    parent=read(REPO/cfg['parent_configuration'])
    require(digest(REPO/cfg['parent_configuration'])==cfg['parent_configuration_sha256'],'Changed parent configuration')
    require(cfg['parameters']==parent['parameters'] and cfg['ligand_parameters']==parent['ligand_parameters'],'Source coefficients changed')
    require(digest(cfg['author_ode'])==cfg['author_ode_sha256'],'Changed author equations')
    tasks=jobs(cfg)
    paths=[PROTOCOL,Path(__file__).resolve(),REPO/'embryo/tristable.py',REPO/'embryo/spatial_ligand.py',
        REPO/'tests/test_network_formation.py',REPO/'docs/regulatory_network_formation.md',
        REPO/cfg['parent_configuration'],Path(cfg['author_ode'])]
    pins={str(p):digest(p) for p in paths}
    root.mkdir(parents=True);(root/'cases').mkdir();(root/'source').mkdir()
    for i,p in enumerate(paths):shutil.copyfile(p,root/'source'/f'{i:02d}-{p.name}')
    write_new(root/'registration.json',dict(registered_at_utc=datetime.now(timezone.utc).isoformat(),
        protocol=cfg,sources_sha256=pins,tasks=tasks,empirical_measurement_gate_unchanged=True))
    for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
        os.environ[name]='1'
    records=[];started=time.perf_counter()
    with ProcessPoolExecutor(max_workers=cfg['execution']['workers'],mp_context=multiprocessing.get_context('spawn')) as pool:
        futures={pool.submit(solve_job,task,cfg,str(root)):task for task in tasks}
        for future in as_completed(futures):
            try:
                records.append(future.result())
            except Exception as error:
                write_new(root/'failure.json',dict(task=futures[future],error=repr(error),completed=len(records)))
                for pending in futures:pending.cancel()
                raise
            progress=dict(completed=len(records),total=len(tasks),elapsed_seconds=time.perf_counter()-started,last=records[-1]['key'])
            tmp=root/'progress.tmp';tmp.write_text(json.dumps(progress,indent=2)+'\n');tmp.replace(root/'progress.json')
            if len(records)%5==0:print(json.dumps(progress),flush=True)
    require(all(digest(p)==pins[str(p)] for p in paths),'Source changed during execution')
    result=summarize(root,cfg,records);result['elapsed_seconds']=time.perf_counter()-started
    result['cases']=records
    write_new(root/'result.json',result)
    write_new(root/'completion.json',dict(result_sha256=digest(root/'result.json'),registration_sha256=digest(root/'registration.json')))
    print(json.dumps(dict(complete=True,numerical_checks_passed=result['numerical_checks_passed'],
        failed_checks=result['failed_checks'],output=str(root)),indent=2),flush=True)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--execute',action='store_true')
    args=parser.parse_args()
    require(args.execute,'Read the protocol and pass --execute')
    run(args.output)
