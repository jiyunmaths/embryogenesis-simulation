"""Independent complete wait+challenge BDF audit; no experiment imports."""
import hashlib
import json
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp, trapezoid

R=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/delayed-crossed-age-response')
O=Path(__file__).parent
read=lambda p:json.loads(Path(p).read_text())
digest=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
T=np.arange(41)*.15;W=np.arange(161)*.15


def check(ok,message):
    if not ok:raise ValueError(message)


def rms(w):return float(np.sqrt(trapezoid(np.mean(w*w,axis=1),T)/6.))


def integrate(initial,delta,times):
    def fun(t,y):
        a,b=y.reshape(2,16)
        return np.stack((a*a/b-a+.02*(delta@a),2*(a*a-b)+.55*(delta@b))).ravel()
    s=solve_ivp(fun,(0,float(times[-1])),initial.ravel(),method='BDF',t_eval=times,rtol=1e-12,atol=1e-14)
    check(s.success and np.isfinite(s.y).all() and (s.y>0).all(),'Independent BDF integration')
    return s.y.T.reshape(len(times),2,16)


def contrasts(w):
    e={(env,age):w[env,age,'high']-w[env,age,'low'] for env in [18,78] for age in [18,78]}
    return {**{f'state_separation_env{env}_state{age}':x for (env,age),x in e.items()},
        **{f'state_age_at_env{env}':e[env,78]-e[env,18] for env in [18,78]},
        **{f'environment_age_at_state{age}':e[78,age]-e[18,age] for age in [18,78]},
        'age_interaction':e[78,78]-e[78,18]-e[18,78]+e[18,18]}


began=time.monotonic();p=read(R/'protocol.json');s=read(R/'status.json');summary=read(R/'summary.json')
check(s['state']=='completed_pending_review' and s['completed']==24,'Execution incomplete')
check(s['protocol_sha256']==digest(R/'protocol.json'),'Protocol')
for f,h in {**p['source_sha256'],**p['input_sha256']}.items():check(digest(f)==h,'Input/source drift '+f)
check(len(p['contexts'])==24 and p['delay']==24. and p['challenge_duration']==6.,'Design')
check(len(summary['comparisons'])==54 and len(summary['retention'])==12,'Outcome counts')
data={};waits={};bdfs={};immediate_bdfs={};pins={};reports=[];max_wait=0.;max_path=0.;max_immediate=0.;max_wave=0.
for c in p['contexts']:
    folder=R/c['key'];r=read(folder/'result.json')
    check(r['context']==c and digest(folder/'paths.npz')==r['paths_sha256'],'Output drift')
    check(c['position']=='high' and c['challenge_time']==c['environment_age']+24. and c['challenge_end_time']==c['environment_age']+30.,'Challenge age')
    with np.load(c['relaxation_source']) as z:old={k:z[k].copy() for k in z.files}
    np.testing.assert_allclose(old['times'],W,rtol=0,atol=1e-12)
    v,d=np.array(c['volumes']),np.array(c['delta']);cell=c['cell']
    check(c['ids'][cell]==c['cell_id'] and len(c['ids'])==16,'Target identity')
    check(np.isfinite(v).all() and (v>0).all() and np.isfinite(d).all(),'Geometry arrays')
    mass=v[:,None]*d;check(max(abs(v@d).max(),abs(d.sum(1)).max(),abs(mass-mass.T).max())<1e-10,'Conservative transport')
    initial=np.array(c['transfer_initial'])
    bw=integrate(initial,d,W);waits[c['key']]=dict(bdf=bw,**{m:old['control_'+m] for m in ['dop','radau']})
    for method in ['dop','radau']:
        np.testing.assert_array_equal(old['control_'+method][0],initial)
        end=old['control_'+method][-1]
        np.testing.assert_array_equal(end,c['challenge_initial'][method])
        check(0<c['dose']<=.1*end[0,cell]*v[cell],'Unsafe original dose')
        check(abs(c['post_wait_dose_fractions'][method]-c['dose']/(end[0,cell]*v[cell]))<1e-14,'Dose fraction')
        we=float(abs(np.log(bw/old['control_'+method])).max());max_wait=max(max_wait,we);check(we<=1e-5,'Wait BDF error')
    with np.load(folder/'paths.npz') as z:arrays={k:z[k].copy() for k in z.files}
    np.testing.assert_allclose(arrays['times'],T,rtol=0,atol=1e-12)
    np.testing.assert_allclose(arrays['elapsed_after_transfer'],24+T,rtol=0,atol=1e-12)
    check(0<c['dose']<=.1*bw[-1,0,cell]*v[cell],'BDF dose safety')
    bf={};bi={};errors=[]
    for sign,label in [(0,'control'),(-1,'minus'),(1,'plus')]:
        start=bw[-1].copy();start[0,cell]+=sign*c['dose']/v[cell]
        bf[label]=integrate(start,d,T)
        immediate_start=initial.copy();immediate_start[0,cell]+=sign*c['dose']/v[cell]
        bi[label]=bw[:41].copy() if sign==0 else integrate(immediate_start,d,T)
        for method in ['dop','radau']:
            trial=c['trials'][method][label];u=np.array(trial['initial']);end=old['control_'+method][-1]
            change=(u-end)*v[None,:];expected=np.zeros_like(u);expected[0,cell]=sign*c['dose']
            check(abs(change-expected).max()<=1e-10*c['dose'],'Accounted pulse')
            check(trial['sign']==sign and abs(trial['delivered']-change[0,cell])<=1e-10*c['dose'],'Delivered dose')
            np.testing.assert_array_equal(np.delete(u,cell,axis=1),np.delete(end,cell,axis=1));np.testing.assert_array_equal(u[1],end[1])
            if sign==0:np.testing.assert_array_equal(u,end)
            a=arrays[label+'_'+method];check(a.shape==(41,2,16) and np.isfinite(a).all() and (a>0).all(),'Challenge array')
            np.testing.assert_array_equal(a[0],u)
            err=float(abs(np.log(bf[label]/a)).max());max_path=max(max_path,err);check(err<=1e-5,'Inherited challenge BDF error')
            it=c['immediate_trials'][method][label];iu=np.array(it['initial'])
            np.testing.assert_array_equal(iu,immediate_start)
            ia=arrays['immediate_'+label+'_'+method]
            check(ia.shape==(41,2,16) and np.isfinite(ia).all() and (ia>0).all(),'Immediate array')
            np.testing.assert_array_equal(ia[0],iu)
            if sign==0:np.testing.assert_array_equal(ia,old['control_'+method][:41])
            ie=float(abs(np.log(bi[label]/ia)).max());max_immediate=max(max_immediate,ie);check(ie<=1e-5,'Immediate BDF error')
        recorded=next(x for x in r['trials'] if x['label']==label)
        err=float(abs(np.log(arrays[label+'_dop']/arrays[label+'_radau'])).max())
        check(abs(err-recorded['solver_log_error'])<1e-14 and err<=1e-5,'Production solver error')
        ie=float(abs(np.log(arrays['immediate_'+label+'_dop']/arrays['immediate_'+label+'_radau'])).max())
        check(abs(ie-recorded['immediate_solver_log_error'])<1e-14 and ie<=1e-5,'Immediate solver error')
        errors.append(dict(label=label,production_log_error=err))
    data[c['key']]=arrays;bdfs[c['key']]=bf;immediate_bdfs[c['key']]=bi
    for f in [folder/'paths.npz',folder/'result.json']:pins[str(f)]=digest(f)
    reports.append(dict(context=c['key'],passed=True,trials=errors))
    print(c['key'],'WAIT+CHALLENGE PASS',flush=True)

outcomes=[]
for seed in p['histories']:
    cs=[c for c in p['contexts'] if c['history']==seed]
    check(len(cs)==8 and len(set(c['dose'] for c in cs))==1,'Matched factorial doses')
    minimum=min(waits[c['key']][m][-1,0,c['cell']]*c['volumes'][c['cell']] for c in cs for m in ['dop','radau'])
    check(len(set(c['original_dose'] for c in cs))==1,'Historical doses')
    expected_dose=min(cs[0]['original_dose'],.09*minimum)
    check(cs[0]['dose']==expected_dose,'Common dose calibration')
    plan=next(x for x in p['dose_plan'] if x['history']==seed)
    check(plan['dose']==expected_dose and plan['minimum_post_wait_amount']==minimum,'Dose-plan record')
    for sign,label in [(-1,'minus'),(1,'plus')]:
        waves={m:{} for m in ['dop','radau','bdf']};oldwaves={m:{} for m in ['dop','radau','bdf']}
        for c in cs:
            k=c['environment_age'],c['state_age'],c['state'];cell=c['cell'];scale=c['volumes'][cell]/c['dose'];z=data[c['key']]
            for method in waves:
                source=bdfs[c['key']] if method=='bdf' else z;suffix='' if method=='bdf' else '_'+method
                waves[method][k]=(source[label+suffix][:,:,cell]-source['control'+suffix][:,:,cell])*scale
                np.testing.assert_allclose(waves[method][k][0],[sign,0],rtol=0,atol=1e-9)
            for method in oldwaves:
                if method=='bdf':
                    before=immediate_bdfs[c['key']];oldwaves[method][k]=(before[label][:,:,cell]-before['control'][:,:,cell])*scale
                else:oldwaves[method][k]=(z['immediate_'+label+'_'+method][:,:,cell]-z['immediate_control_'+method][:,:,cell])*scale
            for method in ['dop','radau']:
                max_wave=max(max_wave,float(abs(waves['bdf'][k]-waves[method][k]).max()),float(abs(oldwaves['bdf'][k]-oldwaves[method][k]).max()))
        error=max(float(abs(waves['dop'][k]-waves['radau'][k]).max()) for k in waves['dop'])
        check(error<=1e-5,'Production normalized response')
        immediate_error=max(float(abs(oldwaves['dop'][k]-oldwaves['radau'][k]).max()) for k in oldwaves['dop'])
        check(immediate_error<=1e-5,'Matched immediate normalized response')
        es={m:contrasts(w) for m,w in waves.items()};oldes={m:contrasts(w) for m,w in oldwaves.items()}
        for name in es['dop']:
            rec=next(x for x in summary['comparisons'] if (x['history'],x['sign'],x['effect'])==(seed,sign,name))
            threshold=max(.01,5*rms(es['dop'][name]-es['radau'][name]));values={m:rms(e[name]) for m,e in es.items()}
            check(abs(threshold-rec['threshold'])<1e-14 and abs(error-rec['solver_waveform_max'])<1e-14,'Threshold/error record')
            check(all((v>threshold)==rec['resolved'] for v in values.values()),'Independent classification')
            prior_threshold=max(.01,5*rms(oldes['dop'][name]-oldes['radau'][name]))
            check(abs(prior_threshold-rec['immediate_threshold'])<1e-14 and abs(immediate_error-rec['immediate_solver_waveform_max'])<1e-14,'Immediate threshold/error')
            check(all((rms(e[name])>prior_threshold)==rec['immediate_resolved'] for e in oldes.values()),'Immediate classification')
            for method in ['dop','radau']:
                check(abs(values[method]-rec['distances'][method])<1e-12,'Recorded effect')
                check(abs(rms(oldes[method][name])-rec['immediate_distances'][method])<1e-10,'Prior effect')
                check(abs(rms(es[method][name]-oldes[method][name])-rec['delay_waveform_change_rms'][method])<1e-12,'Delay waveform change')
            outcomes.append(dict(rec,bdf_distance=values['bdf'],bdf_immediate_distance=rms(oldes['bdf'][name])))
    for env in [18,78]:
        for age in [18,78]:
            low,high=[next(c for c in cs if (c['environment_age'],c['state_age'],c['state'])==(env,age,state)) for state in ['low','high']]
            rec=next(x for x in summary['retention'] if (x['history'],x['environment_age'],x['state_age'])==(seed,env,age));cell=low['cell']
            np.testing.assert_array_equal(rec['wait_times'],W);np.testing.assert_array_equal(rec['challenge_times_after_transfer'],24+T)
            for method in ['dop','radau']:
                for stage,a,b in [('wait',waits[low['key']][method],waits[high['key']][method]),
                                  ('challenge',data[low['key']]['control_'+method],data[high['key']]['control_'+method])]:
                    log=np.log(a/b);target=np.sqrt(np.mean(log[:,:,cell]**2,axis=1));neighbors=np.sqrt(np.mean(np.delete(log,cell,axis=2)**2,axis=(1,2)))
                    np.testing.assert_array_equal(target,rec['separation'][method][stage]['target_log_rms'])
                    np.testing.assert_array_equal(neighbors,rec['separation'][method][stage]['neighbor_log_rms'])
check(max_wave<=1e-5 and len(outcomes)==54,'Final audit')
for f in [R/'protocol.json',R/'summary.json',R/'status.json']:pins[str(f)]=digest(f)
out=dict(passed=True,contexts=24,reused_waits=24,new_challenges=72,new_matched_immediate_pulses=48,classifications=108,comparisons=outcomes,reports=reports,
    max_bdf_wait_log_error=max_wait,max_bdf_challenge_log_error=max_path,max_bdf_immediate_log_error=max_immediate,max_bdf_waveform_error=max_wave,
    protocol_sha256=digest(R/'protocol.json'),evidence_sha256=pins,review_source_sha256=digest(__file__),seconds=time.monotonic()-began,
    scope='Frozen geometry with evolving finite neighbors, 24-unit wait plus six-unit challenge, high recipient, three existing histories. Includes solver error through the full wait. No equilibrium, moving-geometry or cell-intrinsic memory claim.')
(O/'review.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
print('REVIEW PASS',out['seconds'],flush=True)
