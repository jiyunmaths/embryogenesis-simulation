"""Independent saved-array review; no new dynamics or fitting."""
from pathlib import Path
import hashlib
import json
import numpy as np
from scipy.stats import spearmanr
from review_joint_marker import collapsed

BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
ROOT=BASE/'g-response-intervention-v1'
SOURCE=BASE/'transient-feasibility-v1-completion'

def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    r=read(ROOT/'result.json');reg=read(ROOT/'registration.json');old=read(SOURCE/'result.json')['fits'][0]
    assert r['status']=='complete' and not r['late_outcomes_opened']
    assert reg['frozen_selection']==old['selected'] and r['targets']==old['training']['rows']
    assert all(sha(p)==h for p,h in reg['source_hashes'].items())
    assert sha(ROOT/'references.npz')==r['arrays_sha256']
    lo,hi=0.,10.
    for _ in range(100):
        n=(lo+hi)/2
        if 10/(1+(n*n/(.9**2*(1+n*n)))**2)>n:lo=n
        else:hi=n
    nc=8/(1+1.8**-4);gc=n/(1+n*n);checked=0;largest=0;initial_roundoff=0;reconstructed={}
    with np.load(ROOT/'references.npz') as arrays,np.load(SOURCE/'full_references.npz') as before:
        assert len(arrays.files)==108
        for branch in r['branches']:
            assert branch['tau_g']==(.1 if branch['label']=='baseline' else 1.)
            for profile in branch['profiles']:
                prefix=profile['embryo']+'_'+profile['arm']+'_';sols=[];observables=[]
                for method in ['Radau','LSODA','BDF']:
                    y=arrays[branch['label']+'_'+prefix+method];n=(y.shape[1]-1)//2
                    initial_roundoff=max(initial_roundoff,float(np.max(abs(y[0]-before[prefix+'Radau'][0]))))
                    # solve_ivp output interpolation may round t=0; the passed input is pinned.
                    np.testing.assert_allclose(y[0],before[prefix+'Radau'][0],rtol=0,atol=8*np.finfo(float).eps*10)
                    if branch['label']=='baseline':np.testing.assert_array_equal(y,before[prefix+method])
                    sols.append(y);rows=[]
                    for state in y:
                        N,G=state[:n],state[n:2*n]
                        rho=None if min(np.ptp(N),np.ptp(G))==0 else float(spearmanr(N,G).statistic)
                        tied=collapsed(np.array([N,G]),1e-6)
                        valid=n>=5 and min(np.ptp(N),np.ptp(G))/10>1e-5 and rho is not None and tied is not None and abs(rho-tied)<=.05
                        rows.append((float(np.mean((N>nc)&(G<gc))),rho,valid));checked+=1
                    observables.append(rows)
                error=max(float(np.max(abs(y-sols[0])))/10 for y in sols);largest=max(largest,error)
                assert abs(error-profile['state_scaled_error'])<1e-14 and (error<=1e-7)==profile['state_passed']
                group=next(g for g in old['selected']['family']['groups'] if g['embryo']==profile['embryo'])
                times=np.linspace(0,group['hours']*old['selected']['parameters'][0],13)
                np.testing.assert_array_equal(times,profile['times'])
                np.testing.assert_allclose(np.exp(-times/branch['tau_g']),profile['initial_memory_multipliers'],rtol=0,atol=1e-14)
                for i,s in enumerate(profile['samples']):
                    values=[o[i] for o in observables];fracs=[v[0] for v in values];rhos=[v[1] for v in values]
                    valid=all(v[2] for v in values) and all(v is not None for v in rhos) and max(rhos)-min(rhos)<=.02
                    assert s['rank_qualified']==valid and s['fraction']==fracs[0]
                    assert abs(s['rho']-rhos[0])<1e-12
                    assert s['fraction_numerical_passed']==(max(fracs)-min(fracs)<=1e-8)
                    y=sols[0][i];delta=y[n:2*n]-profile['reception']*y[-1]/(1+y[:n]**2)
                    assert abs(s['residual_rms_scaled']-np.linalg.norm(delta)/np.sqrt(n)/10)<1e-14
                    reconstructed[branch['label'],profile['experiment'],profile['arm'],profile['embryo'],i]=(fracs[0],rhos[0],valid)
            for litter in branch['summary']['litters']:
                target=next(t for t in r['targets'] if t['experiment']==litter['experiment'])
                for i,sample in enumerate(litter['samples']):
                    ferrors=[abs(target['initial_error'])];rerrors=[];means={}
                    for arm in ['Control','PD03_1']:
                        values=[v for (b,e,a,emb,ti),v in reconstructed.items() if b==branch['label'] and e==litter['experiment'] and a==arm and ti==i]
                        means[arm]=float(np.mean([v[0] for v in values]));qualified=all(v[2] for v in values)
                        rho=float(np.mean([v[1] for v in values])) if qualified else None
                        assert sample['arms'][arm]['fraction']==means[arm]
                        assert sample['arms'][arm]['rank_qualified']==qualified
                        if qualified:
                            assert abs(sample['arms'][arm]['rho']-rho)<1e-12
                            rerrors.append(abs(rho-target['arms'][arm]['observed_rho']))
                        else:assert sample['arms'][arm]['rho'] is None
                        ferrors.append(abs(means[arm]-target['arms'][arm]['observed_fraction']))
                    effect=means['PD03_1']-means['Control']-(target['arms']['PD03_1']['observed_fraction']-target['arms']['Control']['observed_fraction'])
                    ferrors.append(abs(effect));f=max(ferrors)/.1;rank=max(rerrors)/.2 if len(rerrors)==2 else None
                    assert abs(f-sample['fraction_score'])<1e-12 and abs(effect-sample['effect_error'])<1e-12
                    if rank is None:assert sample['rank_score'] is None and not sample['joint_passed']
                    else:
                        assert abs(rank-sample['rank_score'])<1e-12
                        assert (max(f,rank)<=1)==sample['joint_passed']
            ep=[x['samples'][-1] for x in branch['summary']['litters']]
            assert branch['summary']['fraction_score']==max(x['fraction_score'] for x in ep)
            assert branch['summary']['rank_score']==max(x['rank_score'] for x in ep)
            assert abs(branch['summary']['effect_MAE']-np.mean([abs(x['effect_error']) for x in ep]))<1e-12
    report=dict(status='passed',result_sha256=sha(ROOT/'result.json'),reviewer_sha256=sha(Path(__file__)),
        rank_helper_sha256=sha(Path(__file__).with_name('review_joint_marker.py')),pins_verified=len(reg['source_hashes']),
        solver_samples_reconstructed=checked,maximum_scaled_state_discrepancy=largest,baseline_arrays_exact=True,
        maximum_initial_output_roundoff=initial_roundoff,
        late_outcomes_opened=False)
    with (ROOT/'review.json').open('x') as f:json.dump(report,f,indent=2);f.write('\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
