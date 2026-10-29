"""Registered one-generation regulatory material/polarity factorial study."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]))
import argparse,gc,hashlib,importlib.util,json,time,traceback
from datetime import datetime,timezone
import numpy as np
import torch
from scipy.ndimage import label
from scipy.optimize import brentq
from scipy.sparse.csgraph import connected_components
from embryo.regulatory_feedback_gpu import RegulatoryFeedbackGpu
from embryo.regulatory_online_gpu import OnlineRegulatoryInheritanceGpu
from embryo.inheritance_assays import ancestry,compare_histories,event_check
from embryo.geometry_recording import compact_geometry
from embryo.checkpoint_io import write_npz

REPO=Path(__file__).resolve().parents[3]
CONFIG=REPO/'docs/regulatory_mechanics_config.json'
read=lambda p:json.loads(Path(p).read_text())
now=lambda:datetime.now(timezone.utc).isoformat()


def load_module(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    obj=importlib.util.module_from_spec(spec);spec.loader.exec_module(obj);return obj


REF=load_module('accepted_amount_reference',REPO/'archive/study-reviews/2026-10-29-amount-reference/recovery.py')
write,sha,logerr=REF.write,REF.sha,REF.log_error


def verify(p):
    for f,h in p['pinned_sha256'].items():
        assert sha(f)==h,f


def initial(p,indices):
    with np.load(p['original']['formation']) as z:
        both=np.stack((z['Radau'][0].reshape(3,-1),z['Radau'][-1].reshape(3,-1)))
    return both[indices]


def prepare():
    c=read(CONFIG);root=Path(c['root']);assert not root.exists()
    previous=read(Path(c['accepted_reference'])/'protocol.json')
    accepted=read(Path(c['accepted_reference'])/'assessment.json');assert accepted['passed']
    pins=dict(previous['pinned_sha256']);verify(dict(pinned_sha256=pins))
    old=previous['original_protocol'];chem=old['chemistry']
    ns=brentq(lambda z:chem['alpha']/(1+(z*z/(chem['K']**2*(1+z*z)))**2)-z,1e-12,chem['alpha'])
    jobs=[];groups=[]
    for branch,spec in c['branches'].items():
        sets=[('both',[0,1])] if spec['cg']==spec['ca']==0 else [('near_uniform',[0]),('patterned',[1])]
        for name,indices in sets:
            group=f'{branch}_{name}';groups.append(group)
            for clock in c['clocks']:
                jobs.append(dict(key=f'{group}_{clock}',group=group,branch=branch,clock=clock,indices=indices,
                    names=[('near_uniform','patterned')[i] for i in indices],
                    feedback=dict(spec,n_star=ns,origin=c['origin'],ramp_duration=c['ramp_duration'])))
    original_pilot=read(Path(old['sources']['fine']['initial.npz']).parents[1]/'protocol.json')
    extra=[CONFIG,Path(c['design']),Path(__file__),Path(__file__).with_name('audit.py'),
           REPO/'embryo/regulatory_feedback_gpu.py',REPO/'tests/test_regulatory_feedback.py',
           Path(c['accepted_reference'])/'protocol.json',Path(c['accepted_reference'])/'assessment.json']
    for clock in c['clocks']:extra.append(Path(old['sources'][clock]['initial.npz']).with_name('active.npz'))
    for f in extra:pins[str(f.resolve())]=sha(f)
    p=dict(config=c,original=old,chemistry=chem,jobs=jobs,groups=groups,pinned_sha256=pins,
           physical_limits=old['physical_limits'],pair_limits=original_pilot['pair_limits'],
           chemistry_limits=old['config']['limits'],created_utc=now(),independent_histories=[1101],new_histories=0)
    root.mkdir();(root/'sources').mkdir();(root/'pairs').mkdir();(root/'preflight').mkdir()
    for f in extra[:6]:(root/'sources'/f.name).write_bytes(f.read_bytes())
    write(root/'protocol.json',p);write(root/'status.json',dict(state='prepared',paths=len(jobs),created_utc=now()))
    print(json.dumps(dict(state='prepared',paths=len(jobs),groups=len(groups))),flush=True)


def make(p,job,active=False,original_spatial=False,probe=False):
    path=Path(p['original']['sources'][job['clock']]['initial.npz'])
    if active:path=path.with_name('active.npz')
    sim=RegulatoryFeedbackGpu.restore(path)
    sim.attach_regulation(initial(p,job['indices']),p['chemistry'])
    spec=dict(job['feedback'])
    if probe:spec['origin']=sim.time-spec['ramp_duration']
    sim.attach_feedback(spec,original_spatial=original_spatial)
    return sim


def same_nonpolar(a,b,regulatory=True,gm=True):
    names=['phi','target','geometry','phase_carry','rounding']
    if gm:names+=['activator','inhibitor','chemical_correction']
    for key in names:assert torch.equal(getattr(a,key),getattr(b,key)),key
    np.testing.assert_array_equal(a.ids,b.ids)
    for name in ('parents','due'):
        np.testing.assert_array_equal(getattr(a.host,name),getattr(b.host,name))
    assert a.time==b.time and a.host.divisions==b.host.divisions
    for name in ('rng','signal_rng','fate_rng'):assert getattr(a.host,name).bit_generator.state==getattr(b.host,name).bit_generator.state
    if regulatory:
        for k in (1,2):
            for name in ('amounts','corrections','budgets','budget_corrections'):
                assert torch.equal(getattr(a.regulatory,name)[k],getattr(b.regulatory,name)[k]),name


def prefix_error(a,b):
    assert a.ids.tolist()==b.ids.tolist()
    errors=dict(phase=float(abs(a.phi-b.phi).max()),
        effective_phase=float(abs(a.phi.double()+a.phase_carry-b.phi.double()-b.phase_carry).max()),
        polarity=float(abs(a.polarity-b.polarity).max()),
        regulation=logerr(a.regulatory.concentrations(2).cpu().numpy(),b.regulatory.concentrations(2).cpu().numpy()))
    assert max(errors.values())<1e-5,errors
    return errors


def preflight(root,p):
    records=[]
    for job in p['jobs']:
        for active in (False,True):
            a=make(p,job,active,False,True);b=make(p,job,active,True,True)
            maxima=dict.fromkeys(('phase','effective_phase','polarity','regulation'),0.)
            for k in range(9):
                if k:a.step();b.step()
                a.audit();b.audit()
                for key,value in prefix_error(a,b).items():maxima[key]=max(maxima[key],value)
            record=dict(job=job['key'],active=active,passed=True,errors=maxima)
            records.append(record);write(root/'preflight'/f"{job['key']}_{'active' if active else 'initial'}.json",record)
            del a,b;gc.collect();torch.cuda.empty_cache()
    for clock in p['config']['clocks']:
        job=next(x for x in p['jobs'] if x['branch']=='control' and x['clock']==clock)
        for active in (False,True):
            a=make(p,job,active)
            path=Path(p['original']['sources'][clock]['initial.npz'])
            if active:path=path.with_name('active.npz')
            b=OnlineRegulatoryInheritanceGpu.restore(path);b.attach_regulation(initial(p,job['indices']),p['chemistry'])
            for k in range(9):
                if k:a.step();b.step()
                same_nonpolar(a,b)
            del a,b;gc.collect();torch.cuda.empty_cache()
    job=next(x for x in p['jobs'] if x['branch']=='combined' and x['names']==['patterned'] and x['clock']=='refined')
    a=make(p,job,probe=True);b=make(p,job,probe=True)
    b.activator*=1.1;b.inhibitor*=.9
    for k in range(9):
        if k:a.step();b.step()
        same_nonpolar(a,b,gm=False);assert torch.equal(a.polarity,b.polarity)
    del a,b;gc.collect();torch.cuda.empty_cache()
    result=dict(passed=True,probes=records,passive_reproduction=True,legacy_chemistry_inert=True,
                protocol_sha256=sha(root/'protocol.json'),finished_utc=now())
    write(root/'preflight.json',result);print('All actual-state preflights passed',flush=True)


def moran(g,values):
    z=np.asarray(values)-np.mean(values);den=float(g.sum()*(z@z))
    return None if den<=1e-24 else float(len(z)*(z@g@z)/den)


def observe(sim,p,job):
    r=sim.regulatory;c=p['config'];h=sim.observe(sim.time-c['origin'])
    h['parents']=sim.host.parents.tolist();h['ancestry']=ancestry(h['ids'],h['parents'],p['original']['mother_ids'],sim.event_audits)
    h['dividing_ids']=sorted(sim.host.divisions)
    fields=sim.phi.cpu().numpy()
    h['nondividing_components']=[int(label(f>=.5)[1]) for cell,f in zip(sim.ids,fields) if int(cell) not in sim.host.divisions]
    assert all(x==1 for x in h['nondividing_components'])
    assert h['boundary_occupancy']<p['physical_limits']['boundary_max']
    assert float(torch.linalg.vector_norm(sim.polarity,dim=1).max())<=1+1e-12
    g=r.g.cpu().numpy();v=r.v.cpu().numpy();delta=np.asarray(h['delta'])
    residual=max(abs(delta.sum(1)).max(),abs(v@delta).max(),abs(v[:,None]*delta-(v[:,None]*delta).T).max())
    assert residual<=1e-10 and connected_components(g>0,directed=False,return_labels=False)==1
    h.update(time=sim.time,elapsed=sim.time-c['origin'],volumes=v.tolist(),q=r.q.cpu().tolist(),u=r.u.cpu().tolist(),
             paths={str(k):dict(amounts=r.amounts[k].cpu().tolist(),concentrations=r.concentrations(k).cpu().tolist(),
                      correction=r.corrections[k].cpu().tolist(),budget=r.budgets[k].cpu().tolist()) for k in (1,2)},
             conductance_sum=float(g.sum()/2),transport_residual=float(residual))
    t,a,chi,response=sim.coefficients();h['material']=dict(tension=t.cpu().tolist(),adhesion=a.cpu().tolist(),chi=chi,response=response.cpu().tolist())
    mothers=p['original']['mother_ids'];family=np.array([mothers.index(x[0]) for x in h['ancestry']])
    S=np.zeros((len(mothers),len(family)));S[family,np.arange(len(family))]=1
    ancestral=S@g@S.T;np.fill_diagonal(ancestral,0)
    original=initial(p,job['indices']);h['organization']=[]
    for j,y in enumerate(r.concentrations(2).cpu().numpy()):
        score=np.log(y[0]);fixed=np.log(original[j,0]);old=fixed[family]
        family_mean=np.array([np.sum(v[family==i]*score[family==i])/np.sum(v[family==i]) for i in range(len(mothers))])
        h['organization'].append(dict(log_N_sd=float(np.std(score)),moran=moran(g,score),fixed_moran=moran(g,old),
            ancestor_moran=moran(ancestral,family_mean),ancestor_fixed_moran=moran(ancestral,fixed)))
    return h


def save_native(folder,sim,origin):
    arrays={}
    for i,epoch in enumerate(sim.native_epochs):
        arrays[f'times_{i}']=np.array([x[0]-origin for x in epoch]);arrays[f'ids_{i}']=np.array(epoch[0][1])
        arrays[f'volumes_{i}']=np.array([x[2] for x in epoch]);arrays[f'graphs_{i}']=np.array([x[3] for x in epoch])
    np.savez_compressed(folder/'native-geometry.npz',**arrays)


def live(root,p,job):
    folder=root/job['key'];folder.mkdir();sim=make(p,job);started=time.monotonic();history=[];last=0.
    c=p['config'];steps=round(c['duration']/sim.config.dt);every=round(c['interval']/sim.config.dt)
    baseline=read(Path(c['source'])/job['clock']/'history.json') if job['branch']=='control' else None
    oldgeometry=read(p['original']['reference_sources'][job['clock']]['rows']) if baseline else None
    oldevents=read(Path(c['source'])/job['clock']/'mechanical-events.json') if baseline else None
    offset=len(sim.event_audits);count=0;substep=0.
    try:
        for k in range(steps+1):
            if k:sim.step()
            quality=sim.audit();assert quality['dilution_amount_error']<=p['physical_limits']['dilution_amount_error_max']
            assert bool(torch.isfinite(sim.chemical_correction).all())
            events=sim.event_audits[offset:]
            while count<len(events):
                event_check(events[count],dict(physical_limits=p['physical_limits'],mother_ids=p['original']['mother_ids']))
                if baseline:assert events[count]==oldevents[count]
                for side in ('before','after'):
                    e=sim.regulatory.events[count];substep=max(substep,logerr(e['paths']['1'][side],e['paths']['2'][side]))
                count+=1
            if k%every==0:
                row=observe(sim,p,job);history.append(row)
                substep=max(substep,logerr(row['paths']['1']['concentrations'],row['paths']['2']['concentrations']))
                if baseline:
                    ix=len(history)-1;previous=baseline[ix];compact=compact_geometry(sim)
                    for key in ('time','ids','volumes','centers','delta','chemistry'):assert compact[key]==oldgeometry[ix][key],key
                    for key in ('q','u','paths'):assert row[key]==previous[key],key
            seconds=time.monotonic()-started
            if seconds-last>=30 or k==steps:
                status=dict(state='gpu_running',job=job['key'],elapsed=k*sim.config.dt,duration=c['duration'],
                            seconds=seconds,divisions=count,updated_utc=now())
                write(root/'status.json',status);write(folder/'progress.json',status);write(folder/'history.json',history)
                write(folder/'events.json',sim.regulatory.events);last=seconds
                print(job['key'],round(k*sim.config.dt,4),'/',c['duration'],'divisions',count,flush=True)
        if baseline:
            with np.load(p['original']['sources'][job['clock']]['split.npz']) as z:
                for key in ('phi','phase_carry','rounding','activator','inhibitor','chemical_correction','target'):
                    np.testing.assert_array_equal(getattr(sim,key).cpu().numpy(),z[key])
        save_native(folder,sim,c['origin']);write(folder/'mechanical-events.json',events)
        write_npz(folder/'endpoint-fields.npz',dict(phi=sim.phi.cpu().numpy(),phase_carry=sim.phase_carry.cpu().numpy(),
                   ancestry=np.array(history[-1]['ancestry']),diagnostic_only=np.array(True)),compression=1)
        r=sim.regulatory;lim=p['chemistry_limits']
        checks=dict(substep=substep<lim['chemical_log'],online_budget=r.max_budget_error<lim['online_budget'],
            event=r.max_event_error<lim['event_budget'],birth=r.max_birth_log<lim['birth_log'],
            volume_adjustment=r.max_volume_adjustment<lim['event_volume_adjustment'])
        result=dict(job=job,passed=all(checks.values()),checks=checks,substep_log=substep,divisions=count,
                    complete_generation=count==16,budget_error=r.max_budget_error,event_error=r.max_event_error,
                    birth_log=r.max_birth_log,volume_adjustment=r.max_volume_adjustment,seconds=time.monotonic()-started,
                    baseline_reproduced=bool(baseline),files={name:sha(folder/name) for name in
                    ('history.json','events.json','mechanical-events.json','native-geometry.npz','endpoint-fields.npz')})
        write(folder/'result.json',result);return result
    except Exception:
        write(folder/'failure.json',dict(error=traceback.format_exc(),time=sim.time,updated_utc=now()))
        write(folder/'history.json',history);write(folder/'events.json',sim.regulatory.events)
        save_native(folder,sim,c['origin']);raise
    finally:
        del sim;gc.collect();torch.cuda.empty_cache()


def pair(root,p,jobs):
    a,b=jobs;ha=read(root/a['key']/'history.json');hb=read(root/b['key']/'history.json')
    errors=dict.fromkeys(p['pair_limits'],0.);errors.update(axis_ratio=0.,moran=0.)
    unmatched=[]
    for j in range(len(a['indices'])):
        def rows(h):return [dict(r,chemistry=r['paths']['2']['concentrations'][j]) for r in h]
        e,missing=compare_histories(rows(ha),rows(hb),p['original']['mother_ids'])
        for key,value in e.items():errors[key]=max(errors[key],value)
        unmatched+=missing
        for x,y in zip(ha,hb):
            if sorted(map(tuple,x['ancestry']))!=sorted(map(tuple,y['ancestry'])):continue
            for key in ('moran','fixed_moran','ancestor_moran','ancestor_fixed_moran'):
                u,v=x['organization'][j][key],y['organization'][j][key]
                assert (u is None)==(v is None),'Moran definition differs between clocks'
                if u is not None and v is not None:errors['moran']=max(errors['moran'],abs(u-v))
    errors['axis_ratio']=max(abs(x['axis_ratio']/y['axis_ratio']-1) for x,y in zip(ha,hb))
    ea=read(root/a['key']/'mechanical-events.json');eb=read(root/b['key']/'mechanical-events.json')
    ta={e['parent']:e['time'] for e in ea};tb={e['parent']:e['time'] for e in eb}
    same_events=set(ta)==set(tb)
    errors['event_time_max']=max([abs(ta[m]-tb[m]) for m in set(ta)&set(tb)]+[0.])
    if same_events:
        with np.load(root/a['key']/'endpoint-fields.npz') as x,np.load(root/b['key']/'endpoint-fields.npz') as y:
            lx=[tuple(v) for v in x['ancestry']];ly=[tuple(v) for v in y['ancestry']]
            xp,xc,yp,yc=x['phi'],x['phase_carry'],y['phi'],y['phase_carry']
            assert set(lx)==set(ly)
            errors['effective_phase_max']=max(float(abs(xp[i].astype(float)+xc[i]-yp[ly.index(l)].astype(float)-yc[ly.index(l)]).max()) for i,l in enumerate(lx))
    else:errors['effective_phase_max']=None
    checks={key:errors[key] is not None and errors[key]<=limit for key,limit in p['pair_limits'].items()}
    checks.update(same_divided_mothers=same_events,axis_ratio=errors['axis_ratio']<.01,moran=errors['moran']<.005)
    result=dict(group=a['group'],passed=all(checks.values()),checks=checks,errors=errors,unmatched_times=sorted(set(unmatched)))
    write(root/'pairs'/f"{a['group']}.json",result);return result


def pipeline(root,p):
    verify(p);torch.set_num_threads(1);started=time.monotonic();completed=[]
    try:
        preflight(root,p)
        import audit
        for group in p['groups']:
            jobs=[j for j in p['jobs'] if j['group']==group]
            paths=[live(root,p,j) for j in jobs]
            paired=pair(root,p,jobs)
            reviewed=audit.review_group(root,p,jobs)
            result=dict(group=group,passed=all(x['passed'] for x in paths) and paired['passed'] and reviewed['passed'],
                        paths=paths,pair=paired,audit=reviewed)
            completed.append(result);write(root/'summary.json',dict(passed=all(x['passed'] for x in completed),
                completed_groups=completed,total_groups=len(p['groups']),seconds=time.monotonic()-started))
            audit.report(root,p,completed)
            if not result['passed']:
                write(root/'status.json',dict(state='stopped_on_gate',group=group,updated_utc=now()));return
        verify(p)
        write(root/'status.json',dict(state='complete_reviewed',passed=True,seconds=time.monotonic()-started,updated_utc=now()))
    except Exception:
        write(root/'failure.json',dict(error=traceback.format_exc(),updated_utc=now()))
        write(root/'status.json',dict(state='execution_failed',updated_utc=now()));raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('stage',choices=['prepare','run'])
    args=parser.parse_args()
    if args.stage=='prepare':prepare()
    else:
        root=Path(read(CONFIG)['root']);pipeline(root,read(root/'protocol.json'))
