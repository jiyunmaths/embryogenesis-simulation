"""Independent reconstruction using SciPy ranks and explicit feasible sets."""
from pathlib import Path
import hashlib
import json
import numpy as np
from scipy.stats import spearmanr

BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
ROOT=BASE/'transient-diagnostic-v1'
SOURCE=BASE/'transient-feasibility-v1-completion'

def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def main():
    reg=read(ROOT/'registration.json');r=read(ROOT/'result.json');source=read(SOURCE/'result.json')
    assert r['status']=='complete' and r['new_integrations']==0 and not r['late_outcomes_opened']
    assert all(sha(p)==h for p,h in reg['source_hashes'].items())
    config=read(SOURCE/'registration.json')['config']['parameters']
    assert config==dict(alpha=10.,K=.9,tau_g=.1,tau_f=.1)
    targets=source['fits'][0]['training']['rows'];sets=[];grids=0
    for family in source['fits'][0]['families']:
        with np.load(SOURCE/(family['key']+'.npz')) as d:
            assert sha(SOURCE/(family['key']+'.npz'))==read(SOURCE/(family['key']+'.json'))['grid_sha256']
            p=d['predicted'];littersets=[]
            for i,t in enumerate(targets):
                frac=[np.full(p.shape[1:3],abs(t['initial_error'])/.1)];rank=[]
                valid=np.ones(p.shape[1:3],bool)
                for a,arm in enumerate(['Control','PD03_1']):
                    frac.append(abs(p[i,:,:,a,0]-t['arms'][arm]['observed_fraction'])/.1)
                    rank.append(abs(p[i,:,:,a,1]-t['arms'][arm]['observed_rho'])/.2)
                    valid &= p[i,:,:,a,2]==1
                effect=t['arms']['PD03_1']['observed_fraction']-t['arms']['Control']['observed_fraction']
                frac.append(abs(p[i,:,:,1,0]-p[i,:,:,0,0]-effect)/.1)
                f=np.maximum.reduce(frac);rho=np.maximum.reduce(rank);score=np.where(valid,np.maximum(f,rho),np.inf)
                report=next(x for x in r['families'] if x['experiment']==t['experiment'] and x['key']==family['key'])
                assert report['fraction_feasible']==int((f<=1).sum())
                assert report['rank_feasible']==int((valid&(rho<=1)).sum())
                assert report['joint_feasible']==int((score<=1).sum())
                assert abs(report['best_score']-score.min())<1e-12
                littersets.append(set(map(tuple,np.argwhere(score<=1))))
            sets.append(littersets);grids+=1
    expected=dict(shared_all=any(bool(set.intersection(*ss)) for ss in sets),
        independent_clocks=any(bool(set.intersection(*[{j for i,j in s} for s in ss])) for ss in sets),
        independent_clocks_receptions=any(all(bool(s) for s in ss) for ss in sets),
        independent_all=all(any(bool(ss[i]) for ss in sets) for i in range(4)))
    assert expected==r['hierarchy']
    lookup={(p['fit'],p['embryo'],p['arm'],p['sample']):p for p in r['profiles']};checked=0
    for fit in source['fits']:
        label='full' if fit['excluded'] is None else 'fold_'+fit['excluded']
        with np.load(SOURCE/(label+'_references.npz')) as arrays:
            assert sha(SOURCE/(label+'_references.npz'))==fit['reference_arrays_sha256']
            for row in fit['reference_rows']:
                reception=1 if row['arm']=='Control' else fit['selected']['parameters'][1]
                group=next(g for g in fit['selected']['family']['groups'] if g['embryo']==row['embryo'])
                for ti,y in enumerate(arrays[row['embryo']+'_'+row['arm']+'_Radau']):
                    n=(len(y)-1)//2;N,G=y[:n],y[n:2*n];target=reception*y[-1]/(1+N*N);delta=G-target
                    p=lookup[label,row['embryo'],row['arm'],ti]
                    np.testing.assert_allclose(p['residual_max_scaled'],np.linalg.norm(delta,ord=np.inf)/10,rtol=0,atol=1e-14)
                    np.testing.assert_allclose(p['residual_rms_scaled'],np.linalg.norm(delta)/np.sqrt(n)/10,rtol=0,atol=1e-14)
                    np.testing.assert_allclose(p['rho'],spearmanr(N,G).statistic,rtol=0,atol=1e-12)
                    np.testing.assert_allclose(p['q_rho'],spearmanr(N,target).statistic,rtol=0,atol=1e-12)
                    time=ti/12*group['hours']*fit['selected']['parameters'][0]
                    assert abs(time-p['time'])<1e-14
                    assert abs(p['initial_memory_multiplier']-np.exp(-10*time))<1e-14
                    checked+=1
    for row in r['timing']:
        target=next(t for t in targets if t['experiment']==row['experiment'])
        for ti,sample in enumerate(row['samples']):
            for arm,armrow in sample['arms'].items():
                pp=[p for p in r['profiles'] if p['fit']==row['fit'] and p['experiment']==row['experiment'] and p['arm']==arm and p['sample']==ti]
                for field in ['fraction','rho','q_fraction']:
                    assert abs(armrow[field]-np.mean([p[field] for p in pp]))<1e-12
            armerr=max(abs(a['fraction']-target['arms'][name]['observed_fraction']) for name,a in sample['arms'].items())
            effect=(sample['arms']['PD03_1']['fraction']-sample['arms']['Control']['fraction'])-(target['arms']['PD03_1']['observed_fraction']-target['arms']['Control']['observed_fraction'])
            assert abs(sample['fraction_score']-max(armerr,abs(effect))/.1)<1e-12
            assert abs(sample['rank_score']-max(abs(a['rho']-target['arms'][name]['observed_rho']) for name,a in sample['arms'].items())/.2)<1e-12
        for field in ['fraction','rank','joint']:
            indices=[]
            for i,s in enumerate(row['samples']):
                fp=s['fraction_score']<=1;rp=s['rank_qualified'] and s['rank_score']<=1
                if {'fraction':fp,'rank':rp,'joint':fp and rp}[field]:indices.append(i)
            event=row['first_'+field]
            if not indices:assert event is None
            else:
                assert event['first_index']==indices[0] and event['sample_time']==row['samples'][indices[0]]['time']
    report=dict(status='passed',result_sha256=sha(ROOT/'result.json'),reviewer_sha256=sha(Path(__file__)),pins_verified=len(reg['source_hashes']),
        full_grids_reconstructed=grids,saved_profile_samples_reconstructed=checked,hierarchy=expected,late_outcomes_opened=False)
    with (ROOT/'review.json').open('x') as f:json.dump(report,f,indent=2);f.write('\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
