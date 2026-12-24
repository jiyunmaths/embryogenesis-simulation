"""Check early cohorts and forecasts against independent decoding of the replay arrays."""
import json
from collections import Counter

import numpy as np

from benchmarks.stage_response.circuit_sustained_erk_audit import decode, newton_predict
from benchmarks.stage_response.early_circuit_erk import AGES, DATA, PROTOCOL, REVIEW, circuit, snapshot


def check_outcome(raw,endpoint,result,saved):
    use = [(key,r) for key,r in sorted(raw.items())
           if r['truth']!='unclassified' and (endpoint!='single_positive' or r['truth']!='DP')]
    unit = np.array([key[0] for key,_ in use],dtype=str)
    y = np.array([int(r['truth']!='EPI' if endpoint=='any_gata6' else r['truth']=='PrE') for _,r in use],int)
    positive,negative = set(unit[y==1]),set(unit[y==0])
    assert (len(y),int(y.sum()),len(positive),len(negative),len(positive&negative))==(
        result['cells'],result['positive_cells'],result['positive_preparations'],result['negative_preparations'],
        result['mixed_preparations'])
    if min(len(positive),len(negative))<2:
        assert result['gain'] is None and (saved is None or endpoint not in saved)
        return 0,0.
    assert result['status']==('sparse' if len(positive&negative)<5 else 'scored')
    groups=Counter(unit)
    w=np.array([1/groups[u] for u in unit])
    archived = {(r['embryo'],r['track']):r['p'] for r in saved[endpoint]['predictions']} if saved else None
    if archived is not None:
        assert set(archived)=={key for key,_ in use}
    scores={}
    maxerr=0.
    for model,fields in [('early',('early',)),('duration',('duration',)),('early_duration',('early','duration')),
                         ('minute60',('minute60',))]:
        x=np.array([[r[f] for f in fields] for _,r in use])
        p=np.empty(len(y))
        for u in groups:
            test=unit==u
            p[test]=newton_predict(x,np.zeros(len(y)),y,~test,w)
        if archived is not None:
            err=np.max(abs(p-[archived[key][model] for key,_ in use]))
            assert err<1e-6
            maxerr=max(maxerr,float(err))
        scores[model] = np.array([-np.log(np.where(y[unit==u],p[unit==u],1-p[unit==u])).mean() for u in groups])
        assert abs(scores[model].mean()-result['models'][model]['logloss'])<1e-7
    gains=scores['early']-scores['duration']
    assert abs(gains.mean()-result['gain']['gain'])<1e-7
    assert int((gains>0).sum())==result['gain']['embryos_improved']
    return len(y)*len(scores) if archived else 0,maxerr


def main():
    summary=json.loads((REVIEW/'summary.json').read_text())
    tracks=json.loads((REVIEW/'tracks.json').read_text())
    heldout=json.loads((REVIEW/'predictions.json').read_text())
    assert summary['hashes'][PROTOCOL.name]==circuit.sha(PROTOCOL)
    n_scenes,n_prob,maxerr=0,0,0.
    for age in AGES:
        path=snapshot(DATA,age)
        assert circuit.sha(path)==summary['hashes'][path.name]
        age_data=summary['ages'][str(age)]
        with np.load(path) as z:
            state,bounds=z['state'],z['bounds']
            np.testing.assert_array_equal(z['minutes'],[*range(0,61,5),115])
            np.testing.assert_array_equal(z['lags'],np.rint(z['minutes']*np.log(2)/
                                     (60*np.array([2.3,.5,6.])[:,None]*.0025))*.0025)
        for clock,half in enumerate(circuit.HALF):
            for level in (0,1):
                raw=decode(state[level,clock],bounds)
                n_scenes+=len(raw)
                saved=None
                if level==clock==0:
                    saved=heldout[str(age)]
                    for r in tracks[str(age)]:
                        item=raw[r['embryo'],r['track']]
                        assert item['start']==r['start'] and item['truth']==r['truth']
                        np.testing.assert_array_equal(item['ranks'],r['ranks'])
                        assert item['duration']==r['duration']
                scenario=age_data['scenarios'][f'H{half}_level{level}']
                for name in (('double_positive','all_cells') if clock==0 else ('double_positive',)):
                    cohort=raw if name=='all_cells' else {k:r for k,r in raw.items() if r['start']=='DP'}
                    report=scenario[name]
                    assert Counter(r['truth'] for r in cohort.values())==report['final']
                    assert len(cohort)==report['cells'] and len({k[0] for k in cohort})==report['preparations']
                    assert sum(0<r['duration']<60 for r in cohort.values())==report['crossed_median']
                    for endpoint,result in report['outcomes'].items():
                        n,error=check_outcome(cohort,endpoint,result,None if saved is None else saved[name])
                        n_prob+=n
                        maxerr=max(maxerr,error)
    audit=dict(status='passed',ages=list(AGES),cell_windows_across_clocks_and_levels=n_scenes,
               heldout_probabilities_checked=n_prob,max_probability_error=maxerr,
               sha256={f:circuit.sha(REVIEW/f) for f in ('summary.json','tracks.json','predictions.json')})
    (REVIEW/'audit.json').write_text(json.dumps(audit,indent=2)+'\n')
    print(json.dumps(audit,indent=2))


if __name__=='__main__':
    main()
