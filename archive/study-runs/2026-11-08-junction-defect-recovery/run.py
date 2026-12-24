"""Short matched full-domain continuations; keep all parent evidence immutable."""
from concurrent.futures import ProcessPoolExecutor,as_completed
import argparse
import importlib.util
from pathlib import Path
import sys,time,traceback
import numpy as np
HERE=Path(__file__).resolve().parent;REPO=HERE.parents[2];sys.path.insert(0,str(REPO))
from embryo import junction_defect_recovery as diagnostic
from embryo import moving_ternary_stable as model
from embryo import junction_local_challenge as local

def load(name,path):
    s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
profile=load('profile_panel',REPO/'archive/study-runs/2026-11-08-junction-profile-refinement/run.py')
prior=profile.prior
read,write,sha,verify,now,count=prior.read,prior.write,prior.sha,prior.verify,prior.now,prior.count
CONFIG=REPO/'docs/junction_defect_recovery_config.json'


def jobs(c):
    return [dict(key=f'{s}_{p}_eta{a:g}_dt{dt:g}',source=s,profile=p,amplitude=a,dt=dt)
            for s in c['sources'] for p in c['profiles'] for a in c['amplitudes'] for dt in c['clocks']]


def source(c,j):
    parent=read(Path(c['parent'])/'protocol.json')
    local_parent=read(Path(parent['config']['parent'])/'protocol.json')
    u,fixed,index,dx=prior.source(local_parent['config'],j['source'])
    smoothed,masks,weight=diagnostic.prepare(u,index,dx,c['smoothing_core'],c['smoothing_outer'],c['radius'])
    expected=np.array(read(Path(c['parent'])/'report.json')['anchors'][j['source']]['reconstructed_center'])
    if np.max(abs(smoothed[:,index[0],index[1]]-expected))>1e-12:raise ValueError('Smoothed center mismatch')
    if not np.array_equal(masks['fixed'],fixed):raise ValueError('Changed boundary mask')
    return (u if j['profile']=='original' else smoothed),masks,index,dx


def source_pins(c):
    root=Path(c['parent']);p=read(root/'protocol.json');pins=p['pins'].copy();verify(pins)
    for n,h in read(root/'artifacts.json').items():
        if sha(root/n)!=h:raise ValueError('Parent artifact changed')
        pins[str(root/n)]=h
    paths=[root/'artifacts.json',root/'status.json',Path(__file__).resolve(),CONFIG,
           REPO/'docs/junction_defect_recovery.md',REPO/'embryo/junction_defect_recovery.py',REPO/'tests/test_junction_defect_recovery.py']
    pins.update({str(p):sha(p) for p in paths});return pins


def observe(u,masks,index,dx,c):
    en,f=model.energy_force(u,model.tensions(),dx,c['delta']);v=model.velocity(u,f,masks['fixed'])
    return dict(energy=float(en),local=float(u[(3,)+index]),peak=float(u[3].max()),integral=float(u[3].sum()*dx*dx),
                phase_rate=float(abs(v).max()),map=diagnostic.maps(u,f,masks,index,c['limits']['sign_floor']))


def qualify():
    if (HERE/'qualification.json').exists():raise ValueError('Preserve existing preflight')
    c=read(CONFIG);pins=source_pins(c);records=[];initial={};cache={}
    for j in jobs(c):
        group=(j['source'],j['profile'])
        if group not in cache:cache[group]=source(c,j)
        u,masks,index,dx=cache[group];v=local.insert(u,index,j['amplitude'])
        p=prior.prior.probe(v,dict(dx=dx,dt=j['dt']),c)
        start=time.monotonic();model.advance(v,model.tensions(),dx,c['delta'],j['dt'],40,masks['fixed'])
        records.append(dict(key=j['key'],**p,seconds_per_step=(time.monotonic()-start)/40))
        if j['amplitude']==0:initial['/'.join(group)]=observe(v,masks,index,dx,c)
    passed=all(max(r['energy_error'],r['force_error'],r['field_error'])<=c['limits']['reference'] and r['restart_error']==0 for r in records)
    verify(pins);q=dict(passed=passed,pins=pins,initial=initial,records=records,created_utc=now());write(HERE/'qualification.json',q)
    print(__import__('json').dumps(dict(passed=passed,initial=initial),indent=2))
    if not passed:raise ValueError('Reference qualification failed')


def prepare(root):
    c=read(CONFIG);q=read(HERE/'qualification.json');verify(q['pins'])
    if not q['passed']:raise ValueError('Passing preflight required')
    for dt in c['clocks']:count(c['end'],dt);count(c['interval'],dt)
    root.mkdir(parents=True,exist_ok=False);(root/'cases').mkdir()
    pins={**q['pins'],str(HERE/'qualification.json'):sha(HERE/'qualification.json')}
    write(root/'protocol.json',dict(config=c,pins=pins,jobs=jobs(c),qualification=q,created_utc=now()))
    write(root/'status.json',dict(state='prepared',completed=[],failed=[],total=len(jobs(c)),updated_utc=now()))


def worker(root,j,c):
    import numba
    numba.set_num_threads(1);folder=root/'cases'/j['key'];folder.mkdir(exist_ok=False);start=time.monotonic();history=[];last=None
    try:
        verify(read(root/'protocol.json')['pins']);original,masks,index,dx=source(c,j)
        u=local.insert(original,index,j['amplitude']);last=u.copy();fields={'p0000':u.copy()}
        history=[dict(time=0.,**observe(u,masks,index,dx,c))]
        max_simplex=float(abs(u.sum(0)-1).max());max_energy=0.;peak=float(u[3].max())
        for k in range(1,count(c['end'],c['interval'])+1):
            u,stats=model.advance(u,model.tensions(),dx,c['delta'],j['dt'],count(c['interval'],j['dt']),masks['fixed']);last=u.copy()
            max_simplex=max(max_simplex,float(stats[2]));max_energy=max(max_energy,float(stats[1]));peak=max(peak,float(stats[4]))
            if max_simplex>c['limits']['simplex']:raise ValueError('Partition gate failed')
            if not np.array_equal(u[:,masks['fixed']],original[:,masks['fixed']]):raise ValueError('Fixed exterior changed')
            history.append(dict(time=k*c['interval'],**observe(u,masks,index,dx,c)));fields[f'p{k:04d}']=u.copy()
            write(folder/'status.json',dict(state='running',time=k*c['interval'],end=c['end'],seconds=time.monotonic()-start,updated_utc=now()))
        probe=prior.prior.probe(u,dict(dx=dx,dt=j['dt']),c)
        passed=max(probe['energy_error'],probe['force_error'],probe['field_error'])<=c['limits']['reference'] and probe['restart_error']==0
        write(folder/'history.json',history);np.savez_compressed(folder/'fields.npz',**fields)
        write(folder/'result.json',dict(complete=True,job=j,numerical_passed=passed,dx=dx,index=list(index),endpoint_reference=probe,
            maximum_simplex_error=max_simplex,maximum_energy_increase=max_energy,maximum_peak=peak,seconds=time.monotonic()-start,
            artifacts={n:sha(folder/n) for n in ['history.json','fields.npz']}))
        write(folder/'status.json',dict(state='complete',seconds=time.monotonic()-start,updated_utc=now()));return j['key']
    except Exception:
        write(folder/'failure.json',dict(job=j,error=traceback.format_exc(),updated_utc=now()));write(folder/'partial_history.json',history)
        if last is not None:np.savez_compressed(folder/'last_completed.npz',u=last)
        raise


def audit(root):
    p=read(root/'protocol.json');verify(p['pins']);c=p['config'];histories={};fields={};results={}
    expected=[k*c['interval'] for k in range(count(c['end'],c['interval'])+1)]
    for j in p['jobs']:
        folder=root/'cases'/j['key'];r=read(folder/'result.json');h=read(folder/'history.json')
        if not r['complete'] or r['job']!=j or [x['time'] for x in h]!=expected:raise ValueError('Incomplete path')
        for n,digest in r['artifacts'].items():
            if sha(folder/n)!=digest:raise ValueError('Changed artifact')
        original,masks,index,dx=source(c,j)
        with np.load(folder/'fields.npz',allow_pickle=False) as f:
            if set(f.files)!={f'p{k:04d}' for k in range(len(h))}:raise ValueError('Missing fields')
            states=[f[f'p{k:04d}'].copy() for k in range(len(h))]
        if not np.array_equal(states[0],local.insert(original,index,j['amplitude'])):raise ValueError('Wrong intervention')
        for k,u in enumerate(states):
            if not np.array_equal(u[:,masks['fixed']],original[:,masks['fixed']]):raise ValueError('Boundary mismatch')
            if observe(u,masks,index,dx,c)!={n:v for n,v in h[k].items() if n!='time'}:raise ValueError('Saved readout mismatch')
        histories[j['key']],fields[j['key']],results[j['key']]=h,states,r
    pairs=[];amplitudes=[];responses=[];recurrences=[]
    def job(s,p,a,dt):return next(j for j in jobs(c) if (j['source'],j['profile'],j['amplitude'],j['dt'])==(s,p,a,dt))
    for s in c['sources']:
        for profile_name in c['profiles']:
            shams=[];sham_pair=None
            for a in c['amplitudes']:
                ja,jb=[job(s,profile_name,a,dt) for dt in c['clocks']];ha,hb=histories[ja['key']],histories[jb['key']]
                diff=max(float(abs(x-y).max()) for x,y in zip(fields[ja['key']],fields[jb['key']]))
                gate=all(results[j['key']]['numerical_passed'] for j in [ja,jb]) and diff<=c['limits']['paired_field'];details={}
                if a:
                    gain_errors={m:local.relative_difference(prior.gains(ha,m),prior.gains(hb,m)) for m in ['peak','local','integral']}
                    gate=gate and all(v<=c['limits']['paired_gain_relative'] for v in gain_errors.values());details['gain_errors']=gain_errors
                else:
                    shams=[ha,hb]
                    slope_error=max(abs(x['map']['site_slope']-y['map']['site_slope']) for x,y in zip(ha,hb))
                    resolved=all(x['map']['site_growth_resolved'] for h in [ha,hb] for x in h)
                    growth_error=max(abs(x['map']['site_growth']-y['map']['site_growth']) for x,y in zip(ha,hb)) if resolved else None
                    zero=all(x['peak']==0 for h in [ha,hb] for x in h)
                    gate=gate and zero and resolved and slope_error<=c['limits']['paired_slope_absolute'] and growth_error<=c['limits']['paired_growth_absolute']
                    details.update(slope_error=slope_error,growth_error=growth_error,exact_absence=zero)
                row=dict(source=s,profile=profile_name,amplitude=a,field_error=diff,passed=bool(gate),**details);pairs.append(row)
                if a==0:sham_pair=row
            r=[diagnostic.recurrence(h,c['limits']['sign_floor']) for h in shams]
            consistent=r[0]['initially_cleared']==r[1]['initially_cleared'] and r[0]['recurred']==r[1]['recurred']
            timing=True
            if all(x['recurred'] for x in r):timing=all(abs(r[0][k]-r[1][k])<=c['interval']+1e-12 for k in ['first_time','confirmation_time'])
            regions=[]
            for h in shams:
                start=h[0]['map']['regions']['core']
                cleared=(start['minimum_slope']>=c['limits']['sign_floor'] and start['growth_resolved'] and start['maximum_growth']<=-c['limits']['sign_floor'])
                regions.append(dict(initial_core_cleared=bool(cleared),initial=h[0]['map']['regions'],final=h[-1]['map']['regions']))
            recurrences.append(dict(source=s,profile=profile_name,clocks=r,regions=regions,
                sham_qualified=bool(sham_pair['passed'] and consistent and timing),
                recurrence_evaluable=bool(all(x['initially_cleared'] for x in r)),
                recurrence_supported=bool(sham_pair['passed'] and consistent and timing and all(x['recurred'] for x in r))))
            for dt in c['clocks']:
                js=[job(s,profile_name,a,dt) for a in c['amplitudes'] if a>0];hs=[histories[j['key']] for j in js]
                errors={m:local.relative_difference(prior.gains(hs[0],m),prior.gains(hs[1],m)) for m in ['local','peak','integral']}
                amplitudes.append(dict(source=s,profile=profile_name,dt=dt,errors=errors,passed=all(v<=c['limits']['amplitude_gain_relative'] for v in errors.values())))
                sham=job(s,profile_name,0.,dt)
                for j,h in zip(js,hs):
                    gains=prior.gains(h,'local')
                    responses.append(dict(job=j,final_gain=float(gains[-1]),maximum_recorded_gain=float(gains.max()),
                        maximum_every_step_peak_gain=results[j['key']]['maximum_peak']/h[0]['peak'],
                        maximum_difference_from_sham=max(float(abs(x-y).max()) for x,y in zip(fields[j['key']],fields[sham['key']])),**local.response_class(gains)))
    return dict(complete=True,paths=len(results),pairs=pairs,amplitude_checks=amplitudes,recurrences=recurrences,responses=responses,
        numerical_passed=all(r['numerical_passed'] for r in results.values()) and all(x['passed'] for x in pairs+amplitudes),
        developmental_integration_allowed=False,new_developmental_histories=0,reviewed_utc=now())


def run(root):
    p=read(root/'protocol.json');verify(p['pins']);c=p['config'];start=time.monotonic();done=[];failed=[]
    if read(root/'status.json')['state']!='prepared':raise ValueError('Fresh study required')
    def status(state):write(root/'status.json',dict(state=state,completed=done,failed=failed,total=len(p['jobs']),seconds=time.monotonic()-start,updated_utc=now()))
    status('running')
    with ProcessPoolExecutor(max_workers=c['workers']) as pool:
        fs={pool.submit(worker,root,j,c):j for j in p['jobs']}
        for f in as_completed(fs):
            try:done.append(f.result())
            except Exception:failed.append(dict(key=fs[f]['key'],error=traceback.format_exc()))
            status('running')
    if failed:status('failed');return
    status('auditing')
    try:
        report=audit(root);write(root/'review.json',report);status('complete');print(__import__('json').dumps(dict(numerical_passed=report['numerical_passed'],seconds=time.monotonic()-start),indent=2),flush=True)
    except Exception:
        write(root/'audit_failure.json',dict(error=traceback.format_exc(),updated_utc=now()));status('audit_failed');raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['qualify','prepare','run','audit']);args=parser.parse_args();root=Path(read(CONFIG)['root'])
    if args.action=='qualify':qualify()
    elif args.action=='prepare':prepare(root)
    elif args.action=='run':run(root)
    else:print(__import__('json').dumps(audit(root),indent=2))
