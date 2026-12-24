"""Bounded local reseeding assay. Parent sources and failed gates are immutable."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import time
import traceback
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))
from embryo import moving_ternary_stable as model
from embryo import junction_local_challenge as diagnostic
CONFIG = REPO/'docs/junction_local_challenge_config.json'


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


prior = load_module('stable_panel', REPO/'archive/study-runs/2026-11-08-moving-ternary-stable/run.py')
precision = load_module('independent_energy', REPO/'archive/study-reviews/2026-11-08-junction-ternary/precision_audit.py')
read, write, sha, verify, count = prior.read, prior.write, prior.sha, prior.verify, prior.count


def now(): return datetime.now(timezone.utc).isoformat()


def source(c, name):
    folder = Path(c['parent'])/'cases'/name
    result = read(folder/'result.json')
    if not result['complete'] or result['job']['seed'] != 0:
        raise ValueError('Complete unseeded source required')
    for artifact, digest in result['artifacts'].items():
        if sha(folder/artifact) != digest: raise ValueError('Source artifact changed')
    with np.load(folder/'fields.npz', allow_pickle=False) as f:
        u = f[c['snapshot']].copy()
    dx = result['job']['dx']
    h = read(folder/'history.json')
    if h[-1]['time'] != c['parent_time']: raise ValueError('Wrong source time')
    obs = model.observe(u, dx, c['delta'], c['radius'])
    if obs['local'] != h[-1]['local']: raise ValueError('Source local readout changed')
    index = tuple(obs['local']['worst_index'])
    x, y = model.coordinates(dx)
    fixed = x*x + y*y >= c['radius']**2
    if fixed[index]: raise ValueError('Selected fixed exterior')
    return u, fixed, index, dx


def jobs(c):
    return [dict(key=f'{name}_eta{a:g}_dt{dt:g}', source=name, amplitude=a, dt=dt)
            for name in c['sources'] for a in c['amplitudes'] for dt in c['clocks']]


def source_pins(c):
    parent = Path(c['parent'])
    pins = read(parent/'protocol.json')['pins'].copy()
    verify(pins)
    paths = [parent/name for name in ['protocol.json', 'review.json', 'status.json']]
    for name in c['sources']:
        paths += [parent/'cases'/name/f for f in ['result.json', 'history.json', 'fields.npz']]
    paths += [Path(__file__).resolve(), CONFIG, REPO/'docs/junction_local_challenge.md',
              REPO/'embryo/junction_local_challenge.py', REPO/'tests/test_junction_local_challenge.py']
    pins.update({str(p):sha(p) for p in paths})
    return pins


def diagnose(u, index, dx, c):
    energies, forces = diagnostic.decompose(u, model.tensions(), dx, c['delta'])
    energy, force = model.energy_force(u, model.tensions(), dx, c['delta'])
    slope = diagnostic.local_slope(u, force, index)
    mp, local_energy = precision.local_energy(u, index, model.tensions(), dx, c['delta'], 1.)
    mp.dps = 100
    derivative = mp.diff(local_energy, mp.mpf(0))
    expected = mp.mpf(slope) * mp.mpf(dx)**2
    tol = mp.mpf(c['limits']['mp_absolute']) + mp.mpf(c['limits']['mp_relative'])*abs(expected)
    finite = []
    for a in c['amplitudes']:
        if a == 0: continue
        change = local_energy(mp.mpf(a)) - local_energy(mp.mpf(0))
        finite.append(dict(amplitude=a, energy_change=float(change), energy_change_mp=mp.nstr(change, 40)))
    q = u[:, index[0], index[1]]
    result = dict(index=list(index), fractions=q.tolist(), dx=dx, energies=energies,
                  slope_density_by_term={k:diagnostic.local_slope(u, f, index) for k,f in forces.items()},
                  total_slope_density=slope, local_growth_coefficient=diagnostic.local_growth(u, force, index),
                  energy_reconstruction_error=abs(sum(energies.values())-energy),
                  force_reconstruction_error=float(np.max(abs(sum(forces.values())-force))),
                  mp_derivative=mp.nstr(derivative, 40), derivative_agreement=bool(abs(derivative-expected)<=tol),
                  finite_insertions=finite)
    result['passed'] = (result['derivative_agreement'] and
                        max(result['energy_reconstruction_error'], result['force_reconstruction_error']) <= c['limits']['reference'])
    return result


def qualify():
    if (HERE/'qualification.json').exists(): raise ValueError('Preserve existing qualification')
    c=read(CONFIG); pins=source_pins(c); states={}; diagnostics={}; records=[]
    for name in c['sources']:
        u, fixed, index, dx = source(c, name)
        states[name] = u, fixed, index, dx
        diagnostics[name] = diagnose(u, index, dx, c)
    for j in jobs(c):
        u, fixed, index, dx = states[j['source']]
        v = diagnostic.insert(u, index, j['amplitude'])
        p = prior.probe(v,dict(dx=dx,dt=j['dt']),c)
        start=time.monotonic()
        model.advance(v,model.tensions(),dx,c['delta'],j['dt'],100,fixed)
        records.append(dict(key=j['key'],**p,seconds_per_step=(time.monotonic()-start)/100))
    verify(pins)
    passed = all(x['passed'] for x in diagnostics.values()) and all(
        max(r['energy_error'],r['force_error'],r['field_error'])<=c['limits']['reference'] and r['restart_error']==0 for r in records)
    report=dict(passed=passed,diagnostics=diagnostics,probes=records,pins=pins,created_utc=now())
    write(HERE/'qualification.json',report)
    print(json.dumps(dict(passed=passed,diagnostics=diagnostics,maximum_force_error=max(r['force_error'] for r in records)),indent=2))
    if not passed: raise ValueError('Preflight failed; no panel launch')


def prepare(root):
    c=read(CONFIG); q=read(HERE/'qualification.json');verify(q['pins'])
    if not q['passed']: raise ValueError('Passing preflight required')
    for dt in c['clocks']: count(c['end'],dt);count(c['interval'],dt)
    root.mkdir(parents=True,exist_ok=False);(root/'cases').mkdir()
    pins={**q['pins'],str(HERE/'qualification.json'):sha(HERE/'qualification.json')}
    write(root/'protocol.json',dict(config=c,jobs=jobs(c),pins=pins,qualification=q,created_utc=now()))
    write(root/'status.json',dict(state='prepared',completed=[],failed=[],total=len(jobs(c)),updated_utc=now()))


def observe(u, index, dx, c):
    en, force=model.energy_force(u,model.tensions(),dx,c['delta'])
    x,y=model.coordinates(dx);fixed=x*x+y*y>=c['radius']**2
    velocity=model.velocity(u,force,fixed)
    return dict(energy=float(en),peak=float(u[3].max()),integral=float(u[3].sum()*dx*dx),
                local=float(u[(3,)+tuple(index)]),local_rate=float(velocity[(3,)+tuple(index)]),
                phase_rate=float(abs(velocity).max()))


def worker(root,j,c):
    import numba
    numba.set_num_threads(1)
    folder=root/'cases'/j['key'];folder.mkdir(exist_ok=False)
    start=time.monotonic();history=[];last=None
    try:
        verify(read(root/'protocol.json')['pins'])
        original,fixed,index,dx=source(c,j['source']);u=diagnostic.insert(original,index,j['amplitude']);last=u.copy()
        h=dict(time=0.,**observe(u,index,dx,c));history.append(h);fields={'p0000':u.copy()}
        max_simplex=float(np.max(abs(u.sum(0)-1)));max_energy_increase=0.;maximum_peak=h['peak']
        for k in range(1,count(c['end'],c['interval'])+1):
            u,stats=model.advance(u,model.tensions(),dx,c['delta'],j['dt'],count(c['interval'],j['dt']),fixed)
            last=u.copy()
            if not np.array_equal(u[:,fixed],original[:,fixed]): raise ValueError('Boundary changed')
            max_simplex=max(max_simplex,float(stats[2]));max_energy_increase=max(max_energy_increase,float(stats[1]));maximum_peak=max(maximum_peak,float(stats[4]))
            if max_simplex>c['limits']['simplex']: raise ValueError('Simplex gate failed')
            history.append(dict(time=k*c['interval'],**observe(u,index,dx,c)));fields[f'p{k:04d}']=u.copy()
            write(folder/'status.json',dict(state='running',time=k*c['interval'],end=c['end'],seconds=time.monotonic()-start,updated_utc=now()))
        probe=prior.probe(u,dict(dx=dx,dt=j['dt']),c)
        numerical=(max(probe['energy_error'],probe['force_error'],probe['field_error'])<=c['limits']['reference'] and probe['restart_error']==0)
        write(folder/'history.json',history);np.savez_compressed(folder/'fields.npz',**fields)
        result=dict(complete=True,job=j,index=list(index),dx=dx,numerical_passed=numerical,endpoint_reference=probe,
                    maximum_simplex_error=max_simplex,maximum_energy_increase=max_energy_increase,maximum_peak=maximum_peak,
                    seconds=time.monotonic()-start,artifacts={name:sha(folder/name) for name in ['history.json','fields.npz']})
        write(folder/'result.json',result);write(folder/'status.json',dict(state='complete',seconds=result['seconds'],updated_utc=now()))
        return j['key']
    except Exception:
        write(folder/'failure.json',dict(job=j,error=traceback.format_exc(),updated_utc=now()))
        write(folder/'partial_history.json',history)
        if last is not None: np.savez_compressed(folder/'last_completed.npz',u=last)
        raise


def gains(h,metric):
    return np.array([x[metric]/h[0][metric] for x in h])


def audit(root):
    p=read(root/'protocol.json');verify(p['pins']);c=p['config'];histories={};fields={};results={};sham_comparisons=[]
    expected_times=[k*c['interval'] for k in range(count(c['end'],c['interval'])+1)]
    for j in p['jobs']:
        folder=root/'cases'/j['key'];r=read(folder/'result.json');h=read(folder/'history.json')
        if not r['complete'] or r['job']!=j or [x['time'] for x in h]!=expected_times: raise ValueError('Incomplete path')
        for name,digest in r['artifacts'].items():
            if sha(folder/name)!=digest:raise ValueError('Artifact changed')
        original,fixed,index,dx=source(c,j['source'])
        with np.load(folder/'fields.npz',allow_pickle=False) as saved:
            if set(saved.files)!={f'p{k:04d}' for k in range(len(h))}:raise ValueError('Missing saved fields')
            states=[saved[f'p{k:04d}'].copy() for k in range(len(h))]
        if not np.array_equal(states[0],diagnostic.insert(original,index,j['amplitude'])):raise ValueError('Incorrect intervention')
        for k,u in enumerate(states):
            if not np.array_equal(u[:,fixed],original[:,fixed]):raise ValueError('Boundary changed')
            if observe(u,index,dx,c)!={key:value for key,value in h[k].items() if key!='time'}:raise ValueError('Readout mismatch')
        histories[j['key']]=h;fields[j['key']]=states;results[j['key']]=r
    pairs=[];amplitude_checks=[];responses=[]
    def job(name,a,dt):return next(j for j in p['jobs'] if j['source']==name and j['amplitude']==a and j['dt']==dt)
    for name in c['sources']:
        for a in c['amplitudes']:
            ja,jb=[job(name,a,dt) for dt in c['clocks']];ha,hb=histories[ja['key']],histories[jb['key']]
            field=max(float(abs(x-y).max()) for x,y in zip(fields[ja['key']],fields[jb['key']]))
            differences={m:diagnostic.relative_difference(gains(ha,m),gains(hb,m)) for m in ['peak','integral','local']} if a else {}
            zero=all(x[m]==0 for h in [ha,hb] for x in h for m in ['peak','local','integral']) if not a else True
            pairs.append(dict(source=name,amplitude=a,field_difference=field,gain_relative_difference=differences,sham_exact_zero=zero,
                              passed=bool(field<=c['limits']['paired_field'] and zero and all(v<=c['limits']['paired_gain_relative'] for v in differences.values()))))
        for dt in c['clocks']:
            seeded=[job(name,a,dt) for a in c['amplitudes'] if a>0]
            ha,hb=[histories[j['key']] for j in seeded]
            differences={m:diagnostic.relative_difference(gains(ha,m),gains(hb,m)) for m in ['peak','integral','local']}
            amplitude_checks.append(dict(source=name,dt=dt,gain_relative_difference=differences,passed=all(v<=c['limits']['amplitude_gain_relative'] for v in differences.values())))
            sham=job(name,0.,dt)
            for j in seeded:
                h=histories[j['key']];g=gains(h,'local')
                delta=max(float(abs(x-y).max()) for x,y in zip(fields[j['key']],fields[sham['key']]))
                sham_comparisons.append(dict(key=j['key'],maximum_field_difference_from_sham=delta))
                responses.append(dict(key=j['key'],source=name,amplitude=j['amplitude'],dt=dt,
                                      initial_local_rate_over_amplitude=h[0]['local_rate']/j['amplitude'],
                                      final_gain=float(g[-1]),maximum_recorded_gain=float(g.max()),
                                      maximum_every_step_peak_gain=results[j['key']]['maximum_peak']/h[0]['peak'],
                                      **diagnostic.response_class(g)))
    decisions=[]
    for name in c['sources']:
        selected=[r for r in responses if r['source']==name]
        numerical=(all(r['numerical_passed'] for k,r in results.items() if r['job']['source']==name)
                   and all(r['passed'] for r in pairs if r['source']==name)
                   and all(r['passed'] for r in amplitude_checks if r['source']==name))
        consistent=len({(r['recorded_growth'],r['final']) for r in selected})==1
        decisions.append(dict(source=name,numerical_passed=numerical,response_consistent=consistent,
                              response_qualified=numerical and consistent,
                              recorded_growth=selected[0]['recorded_growth'] if consistent else None,
                              final=selected[0]['final'] if consistent else 'inconsistent'))
    return dict(complete=True,paths=len(results),paired_comparisons=pairs,amplitude_comparisons=amplitude_checks,
                sham_comparisons=sham_comparisons,responses=responses,source_decisions=decisions,
                numerical_passed=all(d['numerical_passed'] for d in decisions),
                all_responses_qualified=all(d['response_qualified'] for d in decisions),
                developmental_integration_allowed=False,new_developmental_histories=0,reviewed_utc=now())


def run(root):
    p=read(root/'protocol.json');verify(p['pins']);c=p['config'];start=time.monotonic();done=[];failed=[]
    def status(state):
        write(root/'status.json',dict(state=state,completed=done,failed=failed,total=len(p['jobs']),seconds=time.monotonic()-start,updated_utc=now()))
    if read(root/'status.json')['state']!='prepared':raise ValueError('Fresh prepared study required')
    status('running')
    with ProcessPoolExecutor(max_workers=c['workers']) as pool:
        futures={pool.submit(worker,root,j,c):j for j in p['jobs']}
        for f in as_completed(futures):
            j=futures[f]
            try:done.append(f.result())
            except Exception:failed.append(dict(key=j['key'],error=traceback.format_exc()))
            status('running')
    if failed:status('failed');return
    status('auditing')
    try:
        report=audit(root);write(root/'review.json',report);status('complete')
        print(json.dumps(dict(source_decisions=report['source_decisions'],seconds=time.monotonic()-start),indent=2),flush=True)
    except Exception:
        write(root/'audit_failure.json',dict(error=traceback.format_exc(),updated_utc=now()));status('audit_failed');raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['qualify','prepare','run','audit']);args=parser.parse_args();root=Path(read(CONFIG)['root'])
    if args.action=='qualify':qualify()
    elif args.action=='prepare':prepare(root)
    elif args.action=='run':run(root)
    else:print(json.dumps(audit(root),indent=2))
