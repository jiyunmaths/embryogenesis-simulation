"""Reconstruct the observation test from saved predictions, without importing its fitter."""
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import math

BASE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
ROOT = BASE/'observation-bridge-v1'


def read(p):
    return json.loads(p.read_text())


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    registration, result, receipt = [read(ROOT/name) for name in ['registration.json', 'result.json', 'receipt.json']]
    assert sha(ROOT/'result.json') == receipt['result_sha256']
    assert sha(ROOT/'registration.json') == receipt['registration_sha256']
    assert all(sha(Path(p)) == h for p, h in registration['source_hashes'].items())
    starts = [r for r in read(BASE/'prepared/calibration_cells.json') if r['Xpoint']=='sp' and r['TE_ICM']=='ICM']
    by_id = {(r['Embryo_ID'],r['Cell_ID']): r for r in starts}
    out, used, mapping_checks = [], set(), 0
    alpha, K = 10., .9
    # Independent bisection of the homogeneous equilibrium, not project uniform().
    lo, hi = 0., alpha
    for _ in range(100):
        n = (lo+hi)/2
        residual = alpha/(1+(n*n/(K*K*(1+n*n)))**2)-n
        if residual>0: lo=n
        else: hi=n
    g_cut = n/(1+n*n)
    n_cut = .8*alpha/(1+(2*K)**-4)
    for fold in result['folds']:
        t = fold['bridge']['thresholds']
        assert fold['omitted'] not in fold['bridge']['training_litters']
        for saved in fold['evaluation']['cells']:
            key = saved['embryo'],saved['cell_id']
            assert key not in used
            used.add(key)
            raw = by_id[key]
            assert raw['Experiment']==fold['omitted']
            assert raw['Identity.km']==saved['author_class']
            x = [float(raw['CH5.ebLogCor']),float(raw['CH4.ebLogCor'])]
            predicted = x[0]>t[0] and x[1]<t[1]
            assert predicted==saved['predicted_EPI']
            for fn in registration['width_factors']:
                for fg in registration['width_factors']:
                    mapped=[]
                    for j,(cut,factor) in enumerate(zip([n_cut,g_cut],[fn,fg])):
                        z=math.log(cut/(alpha-cut))+(x[j]-t[j])/(factor*fold['bridge']['iqr'][j])
                        mapped.append(alpha/(1+math.exp(-z)))
                    assert all(0<=v<=alpha for v in mapped)
                    assert (mapped[0]>n_cut and mapped[1]<g_cut)==predicted
                    mapping_checks+=1
            out.append((raw,predicted))
    assert used==set(by_id)
    by_embryo=defaultdict(list)
    for r,p in out:
        by_embryo[(r['Experiment'],r['Embryo_ID'])].append((r['Identity.km']=='EPI',p))
    embryo_counts=defaultdict(int)
    for e,_ in by_embryo: embryo_counts[e]+=1
    positive=negative=tp=tn=0.
    errors=defaultdict(list)
    for (e,embryo),rows in by_embryo.items():
        weight=1/(4*embryo_counts[e]*len(rows))
        errors[e].append(sum(int(p)-int(y) for y,p in rows)/len(rows))
        for y,p in rows:
            positive+=weight*y; negative+=weight*(not y)
            tp+=weight*(y and p); tn+=weight*((not y) and (not p))
    balanced=(tp/positive+tn/negative)/2
    litter_errors={e:sum(v)/len(v) for e,v in errors.items()}
    maximum=max(abs(v) for v in litter_errors.values())
    assert abs(balanced-result['out_of_fold']['balanced_accuracy'])<1e-12
    assert abs(maximum-result['max_omitted_litter_fraction_error'])<1e-12
    gates=registration['limits']
    passed=maximum<=gates['max_litter_fraction_error'] and balanced>=gates['min_balanced_accuracy']
    assert passed==result['measurement_gate_pass']
    review=dict(result_sha256=sha(ROOT/'result.json'),source_pins_checked=len(registration['source_hashes']),
                unique_cells_checked=len(used), independently_rebuilt_mapping_checks=mapping_checks,
                balanced_accuracy=balanced, litter_fraction_errors=litter_errors,
                measurement_gate_pass=passed, late_outcomes_opened=False,
                limitation='Measurement label reconstruction only; not absolute concentration calibration or drug-response prediction.')
    with (ROOT/'review.json').open('x') as f:
        json.dump(review,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(review,indent=2))


if __name__=='__main__':
    main()
