"""Bounded engineered G/N transplant on qualified confined moving contacts."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
import hashlib,json,os,resource,traceback,sys
import shutil
from multiprocessing import get_context
from pathlib import Path
import time

import numpy as np
from scipy.integrate import solve_ivp

from embryo.contact_coupling import MaterialLaw
from embryo.moving_identity_bridge import IdentityContactCoupler,tracking_slices
from embryo.power_partition import PowerPartition,PowerPartitionMechanics
from embryo.spatial_ligand import SpatialLigandCircuit


REPO=Path(__file__).resolve().parents[2]
_THREAD_LIMIT=None


def sha(path):
    with Path(path).open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()


def serial(x):
    if isinstance(x,np.ndarray):return x.tolist()
    if isinstance(x,np.generic):return x.item()
    if isinstance(x,dict):return {k:serial(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)):return [serial(v) for v in x]
    return x


def write(path,x):
    path=Path(path);tmp=Path(str(path)+'.tmp');tmp.write_text(json.dumps(serial(x),indent=2,allow_nan=False)+'\n');tmp.replace(path)


def make_mechanics(cfg):
    m=cfg['model'];partition=PowerPartition(5,m['lower'],m['upper'],m['geometric_tolerance'])
    return PowerPartitionMechanics(partition,np.asarray(m['sites']),np.asarray(m['surface_tensions']),
        np.asarray(m['wall_tensions']),np.asarray(m['anchors']),np.asarray(m['tether_stiffness']),
        force_epsilon=m['force_epsilon'],mobility=m['mobility'],volume_tolerance=m['volume_tolerance'],armijo=m['armijo'])


def prepare_source(cfg,source_clock):
    """Explicit concentration-preserving resized construction, not a whole-cell move."""
    base=make_mechanics(cfg);V=base.target_volumes/np.mean(base.target_volumes[:4])
    root=Path(cfg['parent']['root']);arrays={};pins={}
    for origin in ('sham','pulse'):
        filename=f'cases/local-growing-r{source_clock}-p00-{origin}-Radau.npz'
        pin=cfg['parent']['source_hashes'][filename]
        if sha(root/filename)!=pin:raise ValueError('Source changed: '+filename)
        with np.load(root/filename,allow_pickle=False) as z:
            arrays[origin]={k:z[k] for k in ('w2_state','w2_GN','w2_capacities','w2_challenge_parent_index','target_parent',
                'w2_GNR_origin','w2_F_origin','w2_noise_amount','w2_projection_amount')}
        pins[filename]=pin
    target=int(arrays['sham']['target_parent'])
    if target!=int(arrays['pulse']['target_parent']):raise ValueError('Same selected current family required')
    ids=np.flatnonzero(arrays['sham']['w2_challenge_parent_index']==target)
    if len(ids)!=2:raise ValueError('Exactly two verified source descendants required')
    mapping=[('sham',ids[0]),('pulse',ids[0]),('sham',ids[1]),('pulse',ids[1])]
    X=[];F=[];P=[];D=[];FP=[];FD=[];oldV=[];historical={k:[] for k in ('GNR_origin','F_origin','noise_amount','projection_amount')}
    inherited_transport=[]
    for destination,(origin,index) in enumerate(mapping):
        d=arrays[origin];n=len(d['w2_capacities']);z=d['w2_state'];v=d['w2_capacities'][index];ratio=V[destination]/v
        x=z[:4*n].reshape(n,4)[index];gn=d['w2_GN'][index]/np.array([2.202,1.856])
        if not ((origin=='sham' and gn[0]>=.8 and gn[1]<=.1) or (origin=='pulse' and gn[1]>=.8 and gn[0]<=.1)):
            raise ValueError('Pinned selected source is not the registered G/N profile')
        X.append(x);F.append(z[4*n+index]);P.append(z[7*n:10*n].reshape(n,3)[index]*ratio)
        D.append(z[10*n:13*n].reshape(n,3)[index]*ratio)
        FP.append(z[13*n+index]*ratio);FD.append(z[14*n+index]*ratio);oldV.append(v)
        for field in historical:historical[field].append(d['w2_'+field][index]*ratio)
        inherited_transport.append(z[15*n+index]*ratio)
    F=np.r_[F,np.mean(F)];physical=np.r_[np.asarray(X).ravel(),V*F]
    budgets=np.r_[sum(FP),sum(FD),np.asarray(P).ravel(),np.asarray(D).ravel(),np.zeros(8)]
    meta=dict(capacities=V,source_codes=np.array([1,0,1,0]),source_cell_indices=np.array([i for _,i in mapping]),
        source_origins=np.array([o for o,_ in mapping]),source_old_capacities=np.array(oldV),
        capacity_rescaling=V[:4]/np.array(oldV),initial_gene_amounts=V[:4,None]*np.asarray(X)[:,:3],
        initial_medium_concentration=np.array(F[-1]),target_parent=np.array(target),geometric_target_volumes=base.target_volumes.copy(),
        inherited_ligand_transport=np.asarray(inherited_transport))
    meta.update({'inherited_'+k:np.asarray(v) for k,v in historical.items()})
    return physical,budgets,meta,pins


def make_coupler(cfg,source_clock,arm,level,solver):
    initial,budgets,meta,pins=prepare_source(cfg,source_clock);base=make_mechanics(cfg)
    circuit=SpatialLigandCircuit(cfg['parameters'],cfg['ligand_parameters'],meta['capacities'],4,
        initial_ligand_amounts=initial[16:])
    a=cfg['arms'][arm];s=cfg['solvers'][solver];lev=cfg['levels'][level]
    coupler=IdentityContactCoupler(base,circuit,MaterialLaw(**a['law']),clock_factor=cfg['clock_factor'],
        permeability=cfg['permeability'],fixed_chemical_contacts=a['fixed_chemical_contacts'],polarity_enabled=True,
        chemical_method=s['method'],chemical_rtol=s['rtol'],chemical_atol=s['atol'],chemical_max_step=cfg['chemical_max_step'],
        energy_fraction=lev['energy_fraction'],chemical_sample_times=np.arange(401)*.25)
    return coupler,coupler.initial_state(initial,budgets),meta,pins


def tasks(cfg):
    return [dict(source_clock=r,arm=a,level=l,solver=s,key=f'r{r}-{a}-l{l}-{s}')
            for r in cfg['source_clocks'] for a in cfg['arms'] for l in range(len(cfg['levels'])) for s in cfg['solvers']]


def worker_init(runtime):
    global _THREAD_LIMIT
    for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS'):os.environ[key]='1'
    module=Path(runtime['directory'])/'threadpoolctl.py'
    if sha(module)!=runtime['sha256']:raise ValueError('Pinned runtime dependency changed')
    sys.path.insert(0,str(module.parent))
    import threadpoolctl
    if threadpoolctl.__version__!=runtime['version']:raise ValueError('Pinned threadpoolctl version differs')
    from threadpoolctl import threadpool_limits
    _THREAD_LIMIT=threadpool_limits(limits=1)
    _,hard=resource.getrlimit(resource.RLIMIT_AS);cap=8*1024**3
    resource.setrlimit(resource.RLIMIT_AS,(cap if hard==resource.RLIM_INFINITY else min(cap,hard),hard))


def observations(cfg,data):
    z=data['sample_states'];t=data['sample_times'];B=np.array([2.202,1.856,5.6,1.]);V=data['capacities'][:4]
    means=[];ratios=[];codes=[];ts=tracking_slices(4);nv=21
    for end in (90.,100.):
        hi=np.flatnonzero(t==end)[0];lo=np.flatnonzero(t==end-10)[0]
        GN=((z[hi,nv+ts['quad'].start:nv+ts['quad'].stop]-z[lo,nv+ts['quad'].start:nv+ts['quad'].stop])/10).reshape(4,2)
        norm=GN/B[:2];code=np.full(4,3,dtype=int);code[(norm[:,1]>=.8)&(norm[:,0]<=.1)]=0
        code[(norm[:,0]>=.8)&(norm[:,1]<=.1)]=1;code[(norm[:,0]>=.25)&(norm[:,1]>=.25)]=2
        new=z[hi,nv+2:nv+14].reshape(4,3)-data['initial_budgets'][2:14].reshape(4,3)
        marker=np.where(data['source_codes']==1,0,1)
        ratio=new[np.arange(4),marker]/data['initial_gene_amounts'][np.arange(4),marker]
        means.append(GN);codes.append(code);ratios.append(ratio)
    retained=(np.asarray(codes)==data['source_codes']).all(axis=0)
    regenerated=(np.asarray(ratios)>=10).all(axis=0)
    return dict(GN_windows=np.asarray(means),codes=np.asarray(codes),production_ratios=np.asarray(ratios),
        retained=retained,regenerated=regenerated,retained_regenerated=retained&regenerated,
        all_four_retained_regenerated=bool(np.all(retained&regenerated)),
        opposite_late_count=int(np.sum((np.asarray(codes)==1-data['source_codes']).all(axis=0))),
        scope='One engineered four-cell transplant, two inherited source clocks; cells/solvers/controls are not independent histories.')


def run_case(cfg,root,task):
    started=time.perf_counter();coupler,state,meta,pins=make_coupler(cfg,**{k:task[k] for k in ('source_clock','arm','level','solver')})
    initial=state;seen=[];sample_t=[];sample_y=[];internal_t=[];internal_y=[];internal_macro=[];records=[];attempts=[]
    macro=[];force_checks=[]
    def save_macro():
        o=coupler.observe(state);g=o['geometry']
        macro.append(dict(tau=state.tau,mechanical_time=state.mechanical_time,sites=state.sites.copy(),weights=state.weights.copy(),
            areas=g['areas'].copy(),volumes=g['volumes'].copy(),polarity=state.polarity.copy(),chemicals=state.chemicals.copy(),budgets=state.budgets.copy()))
    save_macro();cap=cfg['levels'][task['level']]['cap']
    primary=coupler.mechanical_gradient(state);fine=coupler.mechanical_gradient(state,epsilon=cfg['model']['force_epsilon']/2)
    force_checks.append(dict(mechanical_time=0.,relative_error=float(np.linalg.norm(primary-fine)/max(np.linalg.norm(fine),1e-12))))
    for endpoint in cfg['mechanical_samples'][1:]:
        while state.mechanical_time<endpoint:
            if len(records)>=cfg['maximum_macro_steps']:raise RuntimeError('Fixed macro-step budget exhausted')
            if time.perf_counter()-started>cfg['maximum_case_seconds']:raise RuntimeError('Prospective two-hour path budget exhausted')
            old=state;state,record=coupler.step(state,min(cap,endpoint-state.mechanical_time),mechanical_endpoint=endpoint)
            samples=record['chemical_sample_times'];values=record['chemical_sample_states']
            for t,y in zip(samples,values):
                if not sample_t or t!=sample_t[-1]:sample_t.append(t);sample_y.append(y)
            internal_t.extend(record['chemical_internal_times']);internal_y.extend(record['chemical_internal_states'])
            internal_macro.extend([len(records)]*len(record['chemical_internal_times']))
            records.append(record);attempts.append(record['mechanical']['attempts']);save_macro()
            if len(records)%50==0:
                write(Path(root)/'case_progress'/f'{task["key"]}.json',dict(task,macro_steps=len(records),
                    mechanical_time=state.mechanical_time,chemical_time=state.tau,seconds=time.perf_counter()-started,
                    peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,pid=os.getpid()))
                checkpoint=Path(root)/'case_progress'/f'{task["key"]}-diagnostic.npz'
                with Path(str(checkpoint)+'.tmp').open('wb') as stream:
                    np.savez_compressed(stream,diagnostic_only=np.array(True),sites=state.sites,weights=state.weights,
                        chemicals=state.chemicals,budgets=state.budgets,polarity=state.polarity,
                        mechanical_time=np.array(state.mechanical_time),chemical_time=np.array(state.tau))
                Path(str(checkpoint)+'.tmp').replace(checkpoint)
        if endpoint in cfg['force_check_times']:
            primary=coupler.mechanical_gradient(state);fine=coupler.mechanical_gradient(state,epsilon=cfg['model']['force_epsilon']/2)
            error=float(np.linalg.norm(primary-fine)/max(np.linalg.norm(fine),1e-12))
            force_checks.append(dict(mechanical_time=endpoint,relative_error=error))
    out=dict(meta,initial_physical=initial.chemicals,initial_budgets=initial.budgets,
        sample_times=np.asarray(sample_t),sample_states=np.asarray(sample_y),internal_tau=np.asarray(internal_t),
        internal_state=np.asarray(internal_y),internal_macro_index=np.asarray(internal_macro),
        macro_tau=np.array([m['tau'] for m in macro]),mechanical_times=np.array([m['mechanical_time'] for m in macro]))
    for field in ('sites','weights','areas','volumes','polarity','chemicals','budgets'):
        out['macro_'+field]=np.asarray([m[field] for m in macro])
    fields=('dissipation_prediction','energy_before','energy_after_mechanics','energy_after_chemistry','energy_after_polarity',
        'work_chemistry','work_polarity','energy_accounting_defect','mechanical_interval_clock_residual','mechanical_chemical_clock_residual')
    for field in fields:out[field]=np.asarray([r[field] for r in records])
    out['requested_dt']=np.asarray([r['mechanical']['requested_dt'] for r in records])
    out['accepted_dt']=np.asarray([r['accepted_mechanical_dt'] for r in records])
    out['gradient']=np.asarray([r['mechanical']['gradient'] for r in records])
    out['polarity_target']=np.asarray([r['polarity_target'] for r in records])
    # One uninterrupted opposite-method replay on the exact prescribed contact
    # interpolation supplies a numerical reference, not an extra biological arm.
    def conductance(t):
        if cfg['arms'][task['arm']]['fixed_chemical_contacts']:return cfg['permeability']*out['macro_areas'][0]
        times=out['macro_tau'];i=int(np.clip(np.searchsorted(times,t,side='right')-1,0,len(times)-2))
        f=np.clip((t-times[i])/(times[i+1]-times[i]),0,1)
        return cfg['permeability']*((1-f)*out['macro_areas'][i]+f*out['macro_areas'][i+1])
    other='BDF' if task['solver']=='Radau' else 'Radau'
    ref=solve_ivp(lambda t,y:coupler.augmented_identity_rhs(t,y,conductance),(0.,100.),np.r_[initial.chemicals,initial.budgets],
        jac=lambda t,y:coupler.augmented_identity_jacobian(t,y,conductance),method=other,rtol=1e-12,atol=1e-14,
        max_step=.25,dense_output=True)
    if not ref.success:raise RuntimeError('Declared prescribed-contact reference failed')
    out.update(reference_sample_states=ref.sol(out['sample_times']).T,reference_internal_tau=ref.t,
        reference_internal_state=ref.y.T,reference_solver=np.array(other))
    out['sample_rhs']=np.asarray([coupler.augmented_identity_rhs(float(t),y,conductance) for t,y in zip(out['sample_times'],out['sample_states'])])
    out['jacobian_times']=np.array([0.,50.,100.])
    out['jacobian_probe_states']=np.asarray([out['sample_states'][int(t/.25)] for t in out['jacobian_times']])
    out['jacobian_values']=np.asarray([coupler.augmented_identity_jacobian(float(t),y,conductance)
        for t,y in zip(out['jacobian_times'],out['jacobian_probe_states'])])
    out['physical_upper']=coupler.chemistry.upper_bounds.copy()
    report=observations(cfg,out);upper=coupler.chemistry.upper_bounds
    ref_error=float(np.max(np.abs(out['sample_states'][:,:21]-out['reference_sample_states'][:,:21])/upper))
    thresholds=cfg['thresholds']
    work_scale=max(abs(float(out['dissipation_prediction'].sum())),abs(float(out['work_chemistry'].sum()+out['work_polarity'].sum())),1e-12)
    gates=dict(exact_samples=np.array_equal(out['sample_times'],np.arange(401)*.25),
        finite=all(np.isfinite(v).all() for v in out.values() if isinstance(v,np.ndarray) and v.dtype.kind not in 'US'),
        gene_budget=max(r['gene_budget_residual'] for r in records)<=1e-9,
        ligand_budget=max(r['chemical_budget_residual'] for r in records)<=1e-9,
        volume=float(np.max(abs(out['macro_volumes']/meta['geometric_target_volumes']-1)))<=thresholds['volume'],
        work=abs(float(out['energy_accounting_defect'].sum()))/work_scale<=thresholds['work_budget'],
        force=all(r['relative_error']<=thresholds['force'] for r in force_checks),
        reference=ref_error<=thresholds['solver_normalized'],
        clock=max(float(np.max(abs(out['mechanical_interval_clock_residual']))),float(np.max(abs(out['mechanical_chemical_clock_residual']))))<=thresholds['clock_absolute'])
    root=Path(root);filename=f'cases/{task["key"]}.npz'
    with (root/filename).open('xb') as stream:np.savez_compressed(stream,**out)
    receipt=dict(task,file=filename,sha256=sha(root/filename),complete=True,numerical_pass=all(gates.values()),
        checks=gates,observations=report,source_hashes=pins,macro_steps=len(records),seconds=time.perf_counter()-started,
        reference_error=ref_error,force_checks=force_checks)
    write(root/'case_receipts'/f'{task["key"]}.json',receipt);write(root/'case_attempts'/f'{task["key"]}.json',attempts)
    write(root/'case_progress'/f'{task["key"]}.json',dict(task,complete=True,macro_steps=len(records),
        mechanical_time=state.mechanical_time,chemical_time=state.tau,seconds=time.perf_counter()-started,
        peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,pid=os.getpid()))
    return serial(receipt)



def stop_failed_pool(pool,futures):
    """Cancel queued work and terminate only this executor's in-flight children."""
    for future in futures:future.cancel()
    if hasattr(pool,'terminate_workers'):
        pool.terminate_workers()
    else:
        # Python<3.14: these are this producer's own Process handles only.
        for process in list((getattr(pool,'_processes',None) or {}).values()):
            if process.is_alive():process.terminate()
        pool.shutdown(wait=True,cancel_futures=True)


def run(protocol,root):
    protocol=Path(protocol);cfg=json.loads(protocol.read_text());root=Path(root)
    if len(tasks(cfg))!=32 or cfg['workers']!=8 or cfg['maximum_case_seconds']!=7200:
        raise ValueError('Exactly32 paths, eight single-thread workers and fixed2h/path budget required')
    precheck=REPO/cfg['precheck_path'];receipt=json.loads(precheck.read_text())
    if not receipt.get('passed') or receipt['protocol_sha256']!=sha(protocol):raise ValueError('Exact-protocol preflight required')
    def check_inputs():
        parent=Path(cfg['parent']['root'])
        for name,pin in {**cfg['parent']['hashes'],**cfg['parent']['source_hashes']}.items():
            if sha(parent/name)!=pin:raise ValueError('Pinned source evidence changed: '+name)
        mechanics=cfg['qualified_coupling']
        if sha(Path(mechanics['root'])/'analysis/joint_assessment.json')!=mechanics['joint_assessment_sha256']:
            raise ValueError('Qualified confined-mechanics evidence changed')
        for name,pin in mechanics['literal_reader_hashes'].items():
            if sha(Path(mechanics['root'])/name)!=pin:raise ValueError('Pinned independent geometry/work reader changed: '+name)
        runtime=cfg['runtime_dependency']
        if sha(Path(runtime['directory'])/runtime['module'])!=runtime['sha256']:
            raise ValueError('Pinned worker runtime dependency changed')
    check_inputs()
    for name,pin in receipt['scientific_source_hashes'].items():
        if sha(REPO/name)!=pin:raise ValueError('Scientific source changed since preflight: '+name)
    root.mkdir(exist_ok=False,parents=True)
    sources=dict(receipt['scientific_source_hashes']);sources[cfg['precheck_path']]=sha(precheck)
    for name,pin in sources.items():
        destination=root/'source'/name;destination.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(REPO/name,destination)
    write(root/'sources.json',sources);shutil.copy2(precheck,root/'precheck.json')
    for name in ('cases','case_receipts','case_attempts','case_progress'):(root/name).mkdir()
    write(root/'registration.json',cfg);todo=tasks(cfg);write(root/'tasks.json',todo);rows=[];start=time.perf_counter()
    pool=ProcessPoolExecutor(max_workers=cfg['workers'],mp_context=get_context('spawn'),initializer=worker_init,
        initargs=(cfg['runtime_dependency'],));pending=[]
    try:
        pending=[pool.submit(run_case,cfg,str(root),task) for task in todo]
        for future in as_completed(pending):
            rows.append(future.result());write(root/'progress.json',dict(completed=len(rows),total=len(todo),complete=False,seconds=time.perf_counter()-start))
        pool.shutdown(wait=True)
    except BaseException as error:
        stop_failed_pool(pool,pending)
        write(root/'case_index_partial.json',sorted(rows,key=lambda r:r['key']))
        write(root/'failure.json',dict(error=repr(error),traceback=traceback.format_exc(),completed=len(rows)))
        write(root/'result.json',dict(complete=False,numerical_pass=False,error=repr(error)));raise
    rows.sort(key=lambda r:r['key']);write(root/'case_index.json',rows)
    paired=paired_assessment(cfg,root,rows)
    result=dict(complete=True,numerical_pass=all(r['numerical_pass'] for r in rows) and all(r['passed'] for r in paired['checks']),
        cases=len(rows),rows=rows,paired_assessment=paired,
        seconds=time.perf_counter()-start,new_histories=0,independent_preparations=1,
        scope='Engineered four-cell fixed-volume confined contact bridge; no new zygotes or general free development.')
    for name,pin in sources.items():
        if sha(REPO/name)!=pin or sha(root/'source'/name)!=pin:raise ValueError('Frozen source changed during production: '+name)
    check_inputs()
    write(root/'result.json',result);write(root/'progress.json',dict(complete=True,completed=len(rows),total=32,seconds=time.perf_counter()-start));return result


def paired_assessment(cfg,root,rows):
    root=Path(root);lookup={(r['source_clock'],r['arm'],r['level'],r['solver']):r for r in rows};checks=[]
    def load(row):
        with np.load(root/row['file'],allow_pickle=False) as z:return {k:z[k] for k in ('sample_states','physical_upper')}
    def gate(name,value,limit):checks.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    for row in rows:
        key=(row['source_clock'],row['arm'],row['level'],row['solver']);data=load(row);scale=data['physical_upper']
        if row['solver']=='Radau':
            alt=load(lookup[key[:3]+('BDF',)])
            gate(row['key']+'/coupled_solver',np.max(abs((data['sample_states'][:,:21]-alt['sample_states'][:,:21])/scale)),cfg['thresholds']['solver_normalized'])
        if row['level']==1:
            alt=load(lookup[key[:2]+(0,key[3])]);limit=cfg['thresholds']['full_finest_normalized'] if row['arm']=='full' else cfg['thresholds']['coupled_normalized']
            gate(row['key']+'/coupled_clock',np.max(abs((data['sample_states'][:,:21]-alt['sample_states'][:,:21])/scale)),limit)
    disagreements=[]
    for arm in cfg['arms']:
        candidates=[r for r in rows if r['arm']==arm]
        codes=[r['observations']['codes'] for r in candidates]
        if any(c!=codes[0] for c in codes[1:]):disagreements.append(arm)
    gate('selected_source_clock_cap_solver_band_disagreements',len(disagreements),0)
    effects=[];B=np.array([2.202,1.856])
    for high,low in [('cgca','off'),('full','cgca'),('full_fixed_contacts','full')]:
        estimates=[]
        for clock in cfg['source_clocks']:
            for level in (0,1):
                for solver in cfg['solvers']:
                    a=np.asarray(lookup[clock,high,level,solver]['observations']['GN_windows'])/B
                    b=np.asarray(lookup[clock,low,level,solver]['observations']['GN_windows'])/B
                    estimates.append((clock,level,solver,a-b))
        primary=next(e[3] for e in estimates if e[:3]==(0,1,'Radau'))
        magnitude=float(np.max(abs(primary)));uncertainty=max(float(np.max(abs(e[3]-primary))) for e in estimates)
        effects.append(dict(high=high,low=low,maximum_normalized_GN_effect=magnitude,
            numerical_alternative_spread=uncertainty,resolved=bool(magnitude>=cfg['thresholds']['effect_floor'] and magnitude>cfg['thresholds']['effect_uncertainty_multiple']*uncertainty)))
    return dict(checks=checks,band_disagreements=disagreements,effects=effects,
        scope='Within one engineered preparation; spread includes inherited source clocks, cap refinement and ODE alternatives, not independent sampling error.')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--protocol',required=True);p.add_argument('--output',required=True)
    a=p.parse_args();result=run(a.protocol,a.output);print(json.dumps({k:result[k] for k in ('complete','numerical_pass','cases','seconds')}))
