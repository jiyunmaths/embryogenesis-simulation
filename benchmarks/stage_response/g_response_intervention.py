"""One registered response-time intervention at frozen fitted settings."""
from pathlib import Path
from datetime import datetime, timezone
import copy
import json
import hashlib
import time
import numpy as np
import bounded_response as br
import transient_feasibility as tf

HERE=Path(__file__).resolve().parent
BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
SOURCE=BASE/'transient-feasibility-v1-completion'
ROOT=BASE/'g-response-intervention-v1'
METHODS=['Radau','LSODA','BDF']


def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,data):
    def scalar(x):
        if isinstance(x,np.generic):return x.item()
        raise TypeError(type(x).__name__)
    with p.open('x') as f:json.dump(data,f,indent=2,allow_nan=False,default=scalar);f.write('\n')


def changed_config(cfg,tau):
    out=copy.deepcopy(cfg);out['parameters']['tau_g']=tau;return out


def profile_metrics(sols,r,cfg):
    nc,gc=br.bridge.model_cuts();obs={m:tf.observables(y,nc,gc,10.) for m,y in sols.items()}
    ref=sols['Radau'];n=(ref.shape[1]-1)//2
    state=max(float(np.max(abs(y-ref)))/10 for y in sols.values())
    fractions=np.array([o[:,0] for o in obs.values()]);rhos=np.array([o[:,1] for o in obs.values()])
    qualified=np.all(np.array([o[:,2]==1 for o in obs.values()]),axis=0)&np.all(np.isfinite(rhos),axis=0)&(np.ptp(rhos,axis=0)<=.02)
    fraction_pass=np.ptp(fractions,axis=0)<=1e-8
    q=r*ref[:,-1,None]/(1+ref[:,:n]**2);delta=ref[:,n:2*n]-q
    rms=np.sqrt(np.mean(delta**2,axis=1));ranges=np.ptp(ref[:,n:2*n],axis=1)
    samples=[dict(fraction=float(obs['Radau'][i,0]),rho=float(obs['Radau'][i,1]) if np.isfinite(obs['Radau'][i,1]) else None,
        rank_qualified=bool(qualified[i]),fraction_numerical_passed=bool(fraction_pass[i]),
        residual_rms_scaled=float(rms[i]/10),residual_rms_over_G_range=None if ranges[i]==0 else float(rms[i]/ranges[i])) for i in range(len(ref))]
    return dict(state_scaled_error=state,state_passed=state<=1e-7,endpoint_fraction_passed=bool(fraction_pass[-1]),
        trajectory_fraction_passed=bool(fraction_pass.all()),endpoint_rank_passed=bool(qualified[-1]),
        trajectory_rank_passed=bool(qualified.all()),samples=samples)


def litter_summary(arms,target,initial_error):
    fraction_score=max(abs(initial_error),*[abs(arms[a]['fraction']-target['arms'][a]['observed_fraction']) for a in arms])/.1
    effect=arms['PD03_1']['fraction']-arms['Control']['fraction']
    effect_error=effect-(target['arms']['PD03_1']['observed_fraction']-target['arms']['Control']['observed_fraction'])
    fraction_score=max(fraction_score,abs(effect_error)/.1)
    valid=all(a['rank_qualified'] for a in arms.values())
    rank_score=max(abs(arms[a]['rho']-target['arms'][a]['observed_rho']) for a in arms)/.2 if valid else None
    return dict(arms=arms,effect=effect,effect_error=effect_error,fraction_score=fraction_score,rank_score=rank_score,
        joint_score=max(fraction_score,rank_score) if rank_score is not None else None,
        joint_passed=bool(valid and fraction_score<=1 and rank_score<=1))


def aggregate(profiles,targets):
    out=[]
    for target in targets:
        e=target['experiment'];rows=[]
        for ti in range(13):
            arms={}
            for arm in ['Control','PD03_1']:
                pp=[p['samples'][ti] for p in profiles if p['experiment']==e and p['arm']==arm]
                qualified=all(p['rank_qualified'] for p in pp)
                arms[arm]=dict(fraction=float(np.mean([p['fraction'] for p in pp])),
                    rho=float(np.mean([p['rho'] for p in pp])) if qualified else None,rank_qualified=qualified)
            rows.append(litter_summary(arms,target,target['initial_error']))
        out.append(dict(experiment=e,samples=rows))
    endpoint=[row['samples'][-1] for row in out];qualified=all(x['rank_score'] is not None for x in endpoint)
    f=max(x['fraction_score'] for x in endpoint);r=max(x['rank_score'] for x in endpoint) if qualified else None
    return dict(litters=out,fraction_score=f,rank_score=r,joint_score=max(f,r) if r is not None else None,
        joint_passed=all(x['joint_passed'] for x in endpoint),
        effect_MAE=float(np.mean([abs(x['effect_error']) for x in endpoint])))


def run():
    old=read(SOURCE/'result.json');reg=read(SOURCE/'registration.json');cfg=reg['config'];fit=old['fits'][0]
    assert old['selected_state_fraction_passed'] and old['all_selected_ranks_qualified']
    assert read(SOURCE/'review.json')['result_sha256']==sha(SOURCE/'result.json')
    assert all(sha(p)==h for p,h in reg['source_hashes'].items())
    assert cfg['parameters']==dict(alpha=10.,K=.9,tau_g=.1,tau_f=.1)
    files=[Path(__file__),HERE/'G_RESPONSE_INTERVENTION.md',HERE/'bounded_response.py',HERE/'calibrate.py',HERE/'observation_bridge.py',
        HERE/'transient_feasibility.py',HERE.parents[1]/'tests/test_g_response_intervention.py']
    files += [SOURCE/n for n in ['result.json','review.json','registration.json','full_references.npz']]
    files += [BASE/'transient-diagnostic-v1'/n for n in ['result.json','review.json']]
    pins={str(p):sha(p) for p in files};ROOT.mkdir(exist_ok=False)
    write(ROOT/'registration.json',dict(source_hashes=pins,registered_utc=datetime.now(timezone.utc).isoformat(),
        config=cfg,tau_g_values=[.1,1.],frozen_selection=fit['selected'],late_evaluation_allowed=False))
    start=time.monotonic();branches=[];saved={};targets=fit['training']['rows']
    with np.load(SOURCE/'full_references.npz') as old_arrays:
        assert sha(SOURCE/'full_references.npz')==fit['reference_arrays_sha256']
        for tau,label in [(.1,'baseline'),(1.,'slow_G')]:
            config=changed_config(cfg,tau);profiles=[]
            for group in fit['selected']['family']['groups']:
                times=np.linspace(0,group['hours']*fit['selected']['parameters'][0],13)
                for arm,r in [('Control',1.),('PD03_1',fit['selected']['parameters'][1])]:
                    prefix=group['embryo']+'_'+arm+'_';y0=old_arrays[prefix+'Radau'][0].copy()
                    np.testing.assert_array_equal(y0,old_arrays[group['embryo']+'_Control_Radau'][0])
                    sols={m:old_arrays[prefix+m].copy() if tau==.1 else br.integrate(dict(y0=y0),r,times,config,m) for m in METHODS}
                    metric=profile_metrics(sols,r,config)
                    if tau==.1:
                        original=next(x for x in fit['reference_rows'] if x['embryo']==group['embryo'] and x['arm']==arm)
                        assert metric['samples'][-1]['fraction']==original['fractions']['Radau']
                        assert abs(metric['samples'][-1]['rho']-original['rhos']['Radau'])<1e-12
                    profiles.append(dict(embryo=group['embryo'],experiment=group['experiment'],arm=arm,reception=r,times=times.tolist(),
                        initial_memory_multipliers=np.exp(-times/tau).tolist(),**metric))
                    for m,y in sols.items():saved[label+'_'+prefix+m]=y
            branches.append(dict(label=label,tau_g=tau,profiles=profiles,summary=aggregate(profiles,targets)))
    np.savez_compressed(ROOT/'references.npz',**saved)
    base,slow=[b['summary'] for b in branches]
    paired=[]
    for target in targets:
        e=target['experiment'];b=next(x['samples'][-1] for x in base['litters'] if x['experiment']==e);s=next(x['samples'][-1] for x in slow['litters'] if x['experiment']==e)
        arms={}
        for arm in ['Control','PD03_1']:
            arms[arm]={}
            for field,obsfield in [('fraction','observed_fraction'),('rho','observed_rho')]:
                before,after=b['arms'][arm][field],s['arms'][arm][field];obs=target['arms'][arm][obsfield]
                arms[arm][field]=dict(baseline=before,slow=after,observed=obs,
                    change=None if before is None or after is None else after-before,
                    absolute_error_change=None if before is None or after is None else abs(after-obs)-abs(before-obs))
        paired.append(dict(experiment=e,arms=arms,baseline=b,slow=s))
    result=dict(status='complete',branches=branches,paired=paired,targets=targets,
        state_fraction_passed=all(p['state_passed'] and p['trajectory_fraction_passed'] for b in branches for p in b['profiles']),
        endpoint_ranks_qualified=all(p['endpoint_rank_passed'] for b in branches for p in b['profiles']),
        trajectory_ranks_qualified=all(p['trajectory_rank_passed'] for b in branches for p in b['profiles']),
        both_worst_errors_improved=bool(slow['rank_score'] is not None and slow['fraction_score']<base['fraction_score'] and slow['rank_score']<base['rank_score']),
        arrays_sha256=sha(ROOT/'references.npz'),new_integrations=54,seconds=time.monotonic()-start,late_outcomes_opened=False)
    assert all(sha(p)==h for p,h in pins.items());write(ROOT/'result.json',result)
    print(json.dumps({k:v for k,v in result.items() if k not in ['branches','paired','targets']},indent=2))
    for b in branches:print(b['label'],{k:v for k,v in b['summary'].items() if k!='litters'})

if __name__=='__main__':run()
