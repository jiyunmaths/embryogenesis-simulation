"""Independent reconstruction of minimax grids and selected reference readouts."""
from collections import defaultdict
from pathlib import Path
import hashlib
import json
import sys
import numpy as np
from scipy.stats import spearmanr

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from review_joint_marker import collapsed
BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
ROOT=BASE/'transient-feasibility-v1-completion'


def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    r=read(ROOT/'result.json');reg=read(ROOT/'registration.json')
    assert r['status']=='complete'
    assert r['original_full_references_exactly_reproduced']
    original=Path(reg['original_root'])
    with np.load(original/'full_references.npz') as old,np.load(ROOT/'full_references.npz') as new:
        assert set(old.files)==set(new.files)
        for key in old.files:np.testing.assert_array_equal(old[key],new[key])
    assert all(sha(Path(p))==h for p,h in reg['source_hashes'].items())
    cells=[c for c in read(BASE/'prepared/calibration_cells.json') if c['TE_ICM']=='ICM']
    records=[x for x in read(BASE/'prepared/split.json')['records'] if x['split']=='calibration']
    experiments=sorted({x['Experiment'] for x in records});by=defaultdict(list)
    for c in cells:by[c['Embryo_ID']].append(c)
    fractions={}
    for e in experiments:
        fractions[e]={}
        for arm in ['initial','Control','PD03_1']:
            ids=([k for k,rr in by.items() if rr[0]['Experiment']==e and rr[0]['Xpoint']=='sp'] if arm=='initial'
                 else [rr['Embryo_ID'] for rr in records if rr['Experiment']==e and rr['Treatment']==arm])
            fractions[e][arm]=float(np.mean([sum(x['Identity.km']=='EPI' for x in by[k])/len(by[k]) for k in ids]))
    rank_rows=read(BASE/'joint-marker-v1/result.json')['comparisons']
    correlations={(x['experiment'],x['arm']):x['observed_mean'] for x in rank_rows}
    checked_grids=checked_profiles=0;full_feasible=0;selected_errors=[]
    lo,hi=0.,10.
    for _ in range(100):
        n=(lo+hi)/2
        if 10/(1+(n*n/(.9*.9*(1+n*n)))**2)>n:lo=n
        else:hi=n
    ncut=8/(1+1.8**-4);gcut=n/(1+n*n)
    for fit in r['fits']:
        omitted=fit['excluded'];training=[e for e in experiments if e!=omitted];best=[]
        for report in fit['families']:
            meta=read(ROOT/(report['key']+'.json'));assert meta['training']==training
            assert sha(ROOT/(report['key']+'.npz'))==meta['grid_sha256']
            with np.load(ROOT/(report['key']+'.npz')) as d:
                p=d['predicted'];per=d['per_embryo'];initial=d['initial']
                for ei,e in enumerate(experiments):
                    ix=[i for i,g in enumerate(meta['groups']) if g['experiment']==e]
                    agg=np.mean(per[ix],axis=0);agg[...,2]=np.all(per[ix,...,2]==1,axis=0)
                    np.testing.assert_allclose(agg,p[ei],rtol=0,atol=1e-12,equal_nan=True)
                fe=[];re=[];valid=np.ones(p.shape[1:3],bool)
                for e in training:
                    ei=experiments.index(e);ff=fractions[e]
                    fe.append(np.full(p.shape[1:3],abs(initial[ei]-ff['initial'])/.1))
                    for ai,arm in enumerate(['Control','PD03_1']):
                        fe.append(abs(p[ei,:,:,ai,0]-ff[arm])/.1)
                        re.append(abs(p[ei,:,:,ai,1]-correlations[e,arm])/.2)
                        valid &= p[ei,:,:,ai,2]==1
                    fe.append(abs(p[ei,:,:,1,0]-p[ei,:,:,0,0]-(ff['PD03_1']-ff['Control']))/.1)
                frac=np.max(fe,axis=0);rank=np.max(re,axis=0);valid &= np.isfinite(rank)
                score=np.where(valid,np.maximum(frac,rank),np.inf)
                assert int(np.sum(frac<=1))==report['fraction_feasible']
                assert int(np.sum(valid & (rank<=1)))==report['rank_feasible']
                assert int(np.sum(score<=1))==report['joint_feasible']
                assert int(valid.sum())==report['rank_eligible']
                assert abs(float(frac.min())-report['best_fraction_score'])<1e-12
                if np.isfinite(score).any():
                    assert abs(float(score.min())-report['best_joint_score'])<1e-12
                    best.append(float(score.min()))
                else:assert report['best_joint_score'] is None
                if omitted is None:full_feasible+=int(np.sum(score<=1))
                checked_grids+=1
        chosen=fit['selected']
        if chosen is None:assert not best;continue
        assert abs(chosen['score']-min(best))<1e-12
        label='full' if omitted is None else 'fold_'+omitted
        assert sha(ROOT/(label+'_references.npz'))==fit['reference_arrays_sha256']
        with np.load(ROOT/(label+'_references.npz')) as arrays:
            for row in fit['reference_rows']:
                sols=[];rr=[];qualified=[]
                for method in ['LSODA','Radau','BDF']:
                    y=arrays[row['embryo']+'_'+row['arm']+'_'+method];count=(y.shape[1]-1)//2;pair=y[-1,:2*count].reshape(2,count)
                    frac=float(np.mean((pair[0]>ncut)&(pair[1]<gcut)))
                    rho=None if any(np.ptp(v)==0 for v in pair) else float(spearmanr(*pair).statistic)
                    tied=collapsed(pair,1e-6)
                    assert frac==row['fractions'][method]
                    if rho is None:assert row['rhos'][method] is None
                    else:assert abs(rho-row['rhos'][method])<1e-12
                    qualified.append(count>=5 and min(np.ptp(pair,axis=1))/10>1e-5 and rho is not None and tied is not None and abs(rho-tied)<=.05)
                    sols.append(y);rr.append(rho);checked_profiles+=1
                state=max(float(np.max(abs(y-sols[1])))/10 for y in sols)
                assert abs(state-row['state_scaled_error'])<1e-14
                assert bool(state<=1e-7 and max(row['fractions'].values())-min(row['fractions'].values())<=1e-8)==row['state_fraction_passed']
                rank_ok=all(qualified) and all(v is not None for v in rr) and max(rr)-min(rr)<=.02
                assert rank_ok==row['rank_qualified']
        selected_errors.append(dict(excluded=omitted,grid_score=chosen['score'],training_score=fit['training']['joint_score'],
                                   test_score=fit['test']['joint_score'],test_passed=fit['test']['joint_passed']))
    report=dict(reviewer_sha256=sha(Path(__file__)),result_sha256=sha(ROOT/'result.json'),pins_verified=len(reg['source_hashes']),grids_reconstructed=checked_grids,
                reference_profiles_reconstructed=checked_profiles,full_grid_joint_feasible=full_feasible,
                selected=selected_errors,late_outcomes_opened=False)
    with (ROOT/'review.json').open('x') as f:json.dump(report,f,indent=2);f.write('\n')
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
