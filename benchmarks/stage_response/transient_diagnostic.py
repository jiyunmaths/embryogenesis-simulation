"""Read-only scientific analysis of saved early transient feasibility outputs."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import time
import numpy as np
from scipy.stats import rankdata

HERE=Path(__file__).resolve().parent
BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
SOURCE=BASE/'transient-feasibility-v1-completion'
ROOT=BASE/'transient-diagnostic-v1'


def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,data):
    def scalar(x):
        if isinstance(x,np.generic):return x.item()
        raise TypeError(type(x).__name__)
    with p.open('x') as f:json.dump(data,f,indent=2,allow_nan=False,default=scalar);f.write('\n')


def correlation(x,y,tolerance=0):
    def ranks(v):
        if tolerance==0:return rankdata(v)
        order=np.argsort(v);out=np.empty(len(v));start=0
        while start<len(v):
            stop=start+1
            while stop<len(v) and v[order[stop]]-v[order[start]]<=tolerance:stop+=1
            out[order[start:stop]]=(start+1+stop)/2;start=stop
        return out
    a=ranks(x);b=ranks(y);a-=a.mean();b-=b.mean()
    den=np.linalg.norm(a)*np.linalg.norm(b)
    return None if den==0 else float(np.clip(a@b/den,-1,1))


def metrics(y,reception):
    n=(len(y)-1)//2;N=y[:n];G=y[n:2*n];F=y[-1];q=reception*F/(1+N*N);delta=G-q
    ndot=10/(1+(reception*F*G/.9**2)**2)-N;fdot=(np.mean(N)-F)/.1
    qdot=reception*fdot/(1+N*N)-2*reception*F*N*ndot/(1+N*N)**2
    rho=correlation(N,G);tied=correlation(N,G,1e-6)
    qualified=n>=5 and min(np.ptp(N),np.ptp(G))/10>1e-5 and rho is not None and tied is not None and abs(rho-tied)<=.05
    # Uniform equilibrium is only a fixed readout threshold, not a fitted state.
    nc=8/(1+1.8**-4);lo,hi=0.,10.
    for _ in range(70):
        u=(lo+hi)/2
        if 10/(1+(u*u/(.9**2*(1+u*u)))**2)>u:lo=u
        else:hi=u
    gc=u/(1+u*u)
    rms=float(np.sqrt(np.mean(delta*delta)))
    return dict(fraction=float(np.mean((N>nc)&(G<gc))),rho=rho,collapsed_rho=tied,rank_qualified=bool(qualified),
        inverse_order=bool(qualified and rho<=-.95),residual_max_scaled=float(np.max(abs(delta))/10),
        residual_rms_scaled=rms/10,residual_rms_over_G_range=None if np.ptp(G)==0 else rms/float(np.ptp(G)),
        target_rate_max_scaled=float(np.max(abs(qdot))/10),q_rho=correlation(N,q),
        q_fraction=float(np.mean((N>nc)&(q<gc))))


def local_constraints(p,initial,rows):
    frac=[];rank=[];valid=[]
    for i,row in enumerate(rows):
        arm_target=np.array([row['arms'][a]['observed_fraction'] for a in ['Control','PD03_1']])
        rho_target=np.array([row['arms'][a]['observed_rho'] for a in ['Control','PD03_1']])
        # initial target reconstructed from the frozen full-fit error and prediction.
        initerr=abs(row['initial_error'])/.1
        f=np.maximum(np.max(abs(p[i,...,0]-arm_target),axis=-1)/.1,
            abs((p[i,:,:,1,0]-p[i,:,:,0,0])-(arm_target[1]-arm_target[0]))/.1)
        f=np.maximum(f,initerr)
        r=np.max(abs(p[i,...,1]-rho_target),axis=-1)/.2
        v=np.all(p[i,...,2]==1,axis=-1)&np.isfinite(r)
        frac.append(f);rank.append(r);valid.append(v)
    return np.array(frac),np.array(rank),np.array(valid)


def hierarchy(ok):
    # mapping, litter, clock, reception
    return dict(shared_all=bool(np.any(np.all(ok,axis=1))),
        independent_clocks=bool(np.any(np.all(np.any(ok,axis=2),axis=1))),
        independent_clocks_receptions=bool(np.any(np.all(np.any(ok,axis=(2,3)),axis=1))),
        independent_all=bool(np.all(np.any(ok,axis=(0,2,3)))))


def sampled_intervals(mask,times):
    # Brackets for first sampled true value only; no continuous crossing claim.
    indices=np.flatnonzero(mask)
    if not len(indices):return None
    i=int(indices[0]);return dict(first_index=i,previous_time=None if i==0 else float(times[i-1]),sample_time=float(times[i]))


def analyze(source):
    result=read(source/'result.json');full=result['fits'][0];rows=full['training']['rows']
    grids=[];reports=[];ok=[]
    for family in full['families']:
        with np.load(source/(family['key']+'.npz')) as d:
            f,r,v=local_constraints(d['predicted'],d['initial'],rows);joint=np.where(v,np.maximum(f,r),np.inf)
            ok.append(joint<=1)
            for ei,row in enumerate(rows):
                ij=np.unravel_index(np.argmin(joint[ei]),joint[ei].shape)
                reports.append(dict(experiment=row['experiment'],key=family['key'],widths=family['widths'],
                    fraction_feasible=int(np.sum(f[ei]<=1)),rank_feasible=int(np.sum(v[ei]&(r[ei]<=1))),
                    joint_feasible=int(np.sum(joint[ei]<=1)),best_score=float(joint[ei][ij]),
                    best_clock=float(d['rates'][ij[0]]),best_reception=float(d['signals'][ij[1]])))
    local=[]
    for row in rows:
        rr=[r for r in reports if r['experiment']==row['experiment']]
        local.append(dict(experiment=row['experiment'],best=min(rr,key=lambda r:r['best_score']),
            **{k:sum(r[k] for r in rr) for k in ['fraction_feasible','rank_feasible','joint_feasible']}))
    profiles=[];timing=[];max_residual_error=0.;endpoints=0
    for fit in result['fits']:
        label='full' if fit['excluded'] is None else 'fold_'+fit['excluded'];candidate=fit['selected'];groups=candidate['family']['groups']
        with np.load(source/(label+'_references.npz')) as arrays:
            for row in fit['reference_rows']:
                group=next(g for g in groups if g['embryo']==row['embryo']);r=1. if row['arm']=='Control' else candidate['parameters'][1]
                duration=group['hours']*candidate['parameters'][0];times=np.linspace(0,duration,13)
                bymethod={m:[metrics(y,r) for y in arrays[row['embryo']+'_'+row['arm']+'_'+m]] for m in ['Radau','LSODA','BDF']}
                for m,mm in bymethod.items():
                    assert abs(mm[-1]['fraction']-row['fractions'][m])<=1e-8
                    assert abs(mm[-1]['rho']-row['rhos'][m])<=1e-12
                    endpoints+=1
                for ti,t in enumerate(times):
                    mm=[v[ti] for v in bymethod.values()];ref=dict(mm[0]);values=[x['rho'] for x in mm]
                    ref['rank_qualified']=all(x['rank_qualified'] for x in mm) and all(x is not None for x in values) and max(values)-min(values)<=.02
                    ref['inverse_order']=ref['rank_qualified'] and ref['rho']<=-.95
                    error=max(abs(x['residual_max_scaled']-ref['residual_max_scaled']) for x in mm)
                    max_residual_error=max(max_residual_error,error)
                    assert max(x['fraction'] for x in mm)-min(x['fraction'] for x in mm)<=1e-8
                    profiles.append(dict(fit=label,experiment=row['experiment'],embryo=row['embryo'],arm=row['arm'],sample=ti,time=float(t),
                        time_over_tau=float(t/.1),initial_memory_multiplier=float(np.exp(-t/.1)),**ref))
        for target in rows:
            e=target['experiment'];paired=[]
            for ti in range(13):
                arms={}
                for a in ['Control','PD03_1']:
                    selected=[p for p in profiles if p['fit']==label and p['experiment']==e and p['arm']==a and p['sample']==ti]
                    assert max(x['time'] for x in selected)-min(x['time'] for x in selected)<1e-12
                    arms[a]=dict(fraction=float(np.mean([x['fraction'] for x in selected])),rho=float(np.mean([x['rho'] for x in selected])),
                        qualified=all(x['rank_qualified'] for x in selected),
                        residual_max_scaled=max(x['residual_max_scaled'] for x in selected),
                        inverse_all=all(x['inverse_order'] for x in selected),
                        q_fraction=float(np.mean([x['q_fraction'] for x in selected])))
                f=max(abs(arms[a]['fraction']-target['arms'][a]['observed_fraction'])/.1 for a in arms)
                effect=(arms['PD03_1']['fraction']-arms['Control']['fraction'])-(target['arms']['PD03_1']['observed_fraction']-target['arms']['Control']['observed_fraction'])
                f=max(f,abs(effect)/.1)
                rk=max(abs(arms[a]['rho']-target['arms'][a]['observed_rho'])/.2 for a in arms)
                qual=all(x['qualified'] for x in arms.values())
                paired.append(dict(time=selected[0]['time'],fraction_score=f,rank_score=rk,rank_qualified=qual,arms=arms))
            ts=[x['time'] for x in paired];fpass=[x['fraction_score']<=1 for x in paired];rpass=[x['rank_qualified'] and x['rank_score']<=1 for x in paired]
            timing.append(dict(fit=label,experiment=e,samples=paired,first_fraction=sampled_intervals(fpass,ts),
                first_rank=sampled_intervals(rpass,ts),first_joint=sampled_intervals(np.array(fpass)&rpass,ts)))
    assert max_residual_error<=1e-7
    return dict(status='complete',hierarchy=hierarchy(np.array(ok)),local=local,families=reports,profiles=profiles,timing=timing,
        endpoint_readouts_verified=endpoints,max_residual_solver_discrepancy=max_residual_error,new_integrations=0,late_outcomes_opened=False)


def run():
    source_result=read(SOURCE/'result.json');review=read(SOURCE/'review.json')
    assert source_result['status']=='complete' and source_result['selected_state_fraction_passed'] and source_result['all_selected_ranks_qualified']
    assert review['result_sha256']==sha(SOURCE/'result.json')
    inherited=read(SOURCE/'registration.json')['source_hashes']
    assert all(sha(p)==h for p,h in inherited.items())
    files=[Path(__file__),HERE/'TRANSIENT_DIAGNOSTIC.md',HERE.parents[1]/'tests/test_transient_diagnostic.py']
    files += [SOURCE/n for n in ['result.json','review.json','registration.json']]
    files += sorted(SOURCE.glob('full_w??.npz'))+sorted(SOURCE.glob('*_references.npz'))
    pins={str(p):sha(p) for p in files};ROOT.mkdir(exist_ok=False)
    write(ROOT/'registration.json',dict(registered_utc=datetime.now(timezone.utc).isoformat(),source_hashes=pins,
        source=str(SOURCE),inherited_pins_verified=len(inherited),late_evaluation_allowed=False))
    start=time.monotonic();result=analyze(SOURCE)
    assert all(sha(p)==h for p,h in pins.items())
    result['seconds']=time.monotonic()-start;write(ROOT/'result.json',result)
    print(json.dumps({k:v for k,v in result.items() if k not in ['profiles','timing','families']},indent=2))


if __name__=='__main__':run()
