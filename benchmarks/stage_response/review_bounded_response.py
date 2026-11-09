"""Read-only reconstruction of completed early response grids and selected endpoints."""
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import numpy as np

BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
ROOT=BASE/'bounded-response-v1'


def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    result=read(ROOT/'result.json');reg=read(ROOT/'registration.json')
    assert result['status']=='complete'
    assert all(sha(Path(p))==h for p,h in reg['source_hashes'].items())
    cells=read(BASE/'prepared/calibration_cells.json')
    records=[r for r in read(BASE/'prepared/split.json')['records'] if r['split']=='calibration']
    experiments=sorted({r['Experiment'] for r in records})
    by=defaultdict(list)
    for row in cells:
        if row['TE_ICM']=='ICM':by[row['Embryo_ID']].append(row)
    target={}
    for e in experiments:
        target[e]={}
        for arm in ['initial','Control','PD03_1']:
            ids=([key for key,rr in by.items() if rr[0]['Experiment']==e and rr[0]['Xpoint']=='sp']
                 if arm=='initial' else [r['Embryo_ID'] for r in records if r['Experiment']==e and r['Treatment']==arm])
            target[e][arm]=float(np.mean([sum(r['Identity.km']=='EPI' for r in by[key])/len(by[key]) for key in ids]))
    selected=[];n_grids=0;n_arrays=0
    for fit in result['fits']:
        omitted=fit['excluded'];family_losses=[]
        for family in fit['family_optima']:
            f=family['family'];assert omitted not in f['training'] if omitted else len(f['training'])==4
            assert sha(ROOT/(f['key']+'.npz'))==f['grid_sha256']
            with np.load(ROOT/(f['key']+'.npz')) as d:
                pp=d['predicted'];rates=d['rates'];signals=d['signals'];initial=d['initial']
                errors=[(pp[experiments.index(e),:,:,a]-target[e][arm])**2
                        for e in f['training'] for a,arm in enumerate(['Control','PD03_1'])]
                loss=np.mean(errors,axis=0)
                assert abs(float(loss.min())-family['loss'])<1e-13
                i,j=family['indices'];assert abs(float(loss[i,j])-family['loss'])<1e-13
                family_losses.append(family['loss']);n_grids+=1
                for row in family['training_comparisons']+family['test_comparisons']:
                    ei=experiments.index(row['experiment']);obs=target[row['experiment']]
                    pred=dict(Control=float(pp[ei,i,j,0]),PD03_1=float(pp[ei,i,j,1]),initial=float(initial[ei]))
                    assert pred==row['predicted'] and obs==row['observed']
                    assert abs(row['effect_error']-((pred['PD03_1']-pred['Control'])-(obs['PD03_1']-obs['Control'])))<1e-14
        chosen=fit['selected'];assert chosen['loss']==min(family_losses)
        label='full' if omitted is None else 'fold_'+omitted
        assert sha(ROOT/(label+'_references.npz'))==fit['references']['arrays_sha256']
        # Independent bisection gives the unchanged hard G threshold.
        lo,hi=0.,10.
        for _ in range(100):
            n=(lo+hi)/2
            if 10/(1+(n*n/(.9*.9*(1+n*n)))**2)>n:lo=n
            else:hi=n
        nc=.8*10/(1+(2*.9)**-4);gc=n/(1+n*n)
        with np.load(ROOT/(label+'_references.npz')) as data:
            for row in fit['references']['rows']:
                fs=[];ys=[]
                for method in ['LSODA','Radau','BDF']:
                    y=data[row['embryo']+'_'+row['arm']+'_'+method];count=(y.shape[1]-1)//2
                    frac=float(np.mean((y[-1,:count]>nc)&(y[-1,count:2*count]<gc)))
                    assert frac==row['fractions'][method];fs.append(frac);ys.append(y);n_arrays+=1
                error=max(float(np.max(abs(y-ys[1])))/10 for y in ys)
                assert abs(error-row['max_scaled_state_error'])<1e-15
                numerical=(error<=reg['config']['limits']['state_scaled'] and max(fs)-min(fs)<=reg['config']['limits']['fraction_numerical'])
                assert numerical==row['passed']
        selected+=chosen['test_comparisons'] if omitted else []
    mae=float(np.mean([abs(r['effect_error']) for r in selected]))
    assert abs(mae-result['cv_effect_MAE'])<1e-14
    limits=reg['config']['limits']
    passed=all(max(abs(r['errors'][a]) for a in ['initial','Control','PD03_1'])<=.1 and abs(r['effect_error'])<=.1 for r in selected)
    assert passed==result['cross_validation_passed']
    report=dict(result_sha256=sha(ROOT/'result.json'),source_pins_verified=len(reg['source_hashes']),
                family_grids_verified=n_grids,reference_arrays_verified=n_arrays,
                cv_effect_MAE=mae,cross_validation_passed=passed,numerical_passed=result['numerical_passed'],
                maximum_cv_arm_error=max(abs(r['errors'][a]) for r in selected for a in ['Control','PD03_1']),
                maximum_cv_effect_error=max(abs(r['effect_error']) for r in selected),
                late_outcomes_opened=False)
    with (ROOT/'review.json').open('x') as f:json.dump(report,f,indent=2);f.write('\n')
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
