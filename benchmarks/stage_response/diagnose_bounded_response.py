"""Post hoc feasibility and endpoint-threshold diagnostics on saved early fits."""
import json
from pathlib import Path
import numpy as np

ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/bounded-response-v1')


def main():
    result=json.loads((ROOT/'result.json').read_text());full=result['fits'][0]
    rows=full['selected']['test_comparisons'];experiments=sorted(r['experiment'] for r in rows)
    obs=np.array([[next(r for r in rows if r['experiment']==e)['observed'][a] for a in ['Control','PD03_1']] for e in experiments])
    feasibility=[]
    for f in full['family_optima']:
        with np.load(ROOT/(f['family']['key']+'.npz')) as d:
            pred=d['predicted'];ae=np.max(abs(pred-obs[:,None,None,:]),axis=(0,3))
            ee=np.max(abs((pred[:,:,:,1]-pred[:,:,:,0])-(obs[:,1]-obs[:,0])[:,None,None]),axis=0)
            feasibility.append(dict(widths=f['family']['widths'],passing_candidates=int(np.sum((ae<=.1)&(ee<=.1))),
                minimum_maximum_discrepancy=float(np.maximum(ae,ee).min())))
    changes=[]
    for s in full['threshold_sensitivities']:
        for row in s['comparisons']:
            base=next(q for q in rows if q['experiment']==row['experiment'])
            for a in ['Control','PD03_1']:
                changes.append(dict(change=abs(row['predicted'][a]-base['predicted'][a]),cuts=s['cut_factors'],
                    experiment=row['experiment'],arm=a,baseline=base['predicted'][a],perturbed=row['predicted'][a]))
    largest=max(changes,key=lambda x:x['change']);strip=[]
    lo,hi=0.,10.
    for _ in range(100):
        n=(lo+hi)/2
        if 10/(1+(n*n/(.9*.9*(1+n*n)))**2)>n:lo=n
        else:hi=n
    nc=8/(1+1.8**-4);gc=n/(1+n*n)
    with np.load(ROOT/'full_references.npz') as d:
        for key in d.files:
            if key.startswith(largest['experiment']) and key.endswith(largest['arm']+'_LSODA'):
                y=d[key][-1];count=(len(y)-1)//2;N,G=y[:count],y[count:2*count]
                strip.append(dict(sample=key,cells=count,N_between_base_and_raised_cut_with_low_G=int(np.sum((N>nc)&(N<=1.1*nc)&(G<gc))),
                                  N_median=float(np.median(N))))
    diagnostic=dict(posthoc=True,grid_feasibility=feasibility,largest_full_fit_threshold_change=largest,
                    N_cut=nc,raised_N_cut=1.1*nc,threshold_strip=strip,late_outcomes_opened=False,
                    scope='Saved-grid diagnostic, not continuous optimization or an independent experiment.')
    with (ROOT/'diagnostic.json').open('x') as f:json.dump(diagnostic,f,indent=2);f.write('\n')
    print(json.dumps(diagnostic,indent=2))


if __name__=='__main__':main()
