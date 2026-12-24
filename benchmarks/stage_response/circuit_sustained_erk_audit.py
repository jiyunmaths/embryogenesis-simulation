"""Independently decode primary circuit paths and reproduce held-out endpoint forecasts."""
import json
from collections import Counter
from itertools import groupby

import numpy as np

from benchmarks.stage_response.circuit_sustained_erk import DATA, REVIEW, PROTOCOL
from benchmarks.stage_response.progenitor_circuit_erk_order import sha
from benchmarks.stage_response.sustained_erk_gata6_audit import newton_predict


def decode(state,bounds):
    times,units,cells,_ = state.shape
    assert times==14 and cells==16
    decoded = {}
    for u in range(units):
        for i in range(cells):
            values = state[:-1,u,:,3]
            target = values[:,i,None]
            r = ((values<target).sum(axis=1)-(values>target).sum(axis=1))/cells
            high = [bool(erk>np.median(scene)) for erk,scene in zip(values[:,i],values,strict=True)]
            assert high==(r>0).tolist()
            duration = sum(2.5*(int(a)+int(b)) for a,b in zip(high,high[1:]))
            span = max([len(list(seq))-1 for active,seq in groupby(high) if active] or [0])
            cl = []
            for t in (0,-1):
                g,n = state[t,u,i,:2]/bounds[:2]
                if g>=.25 and n>=.25:
                    cl.append('DP')
                elif n>=.8 and g<=.1:
                    cl.append('EPI')
                elif g>=.8 and n<=.1:
                    cl.append('PrE')
                else:
                    cl.append('unclassified')
            decoded[f'P{u:02}',str(i)] = dict(ranks=r,early=r[0],minute60=r[-1],duration=duration,
                mean_rank=np.mean((r[:-1]+r[1:])/2),longest_run=5*span,start=cl[0],truth=cl[1])
    return decoded


def main():
    summary = json.loads((REVIEW/'summary.json').read_text())
    assert summary['hashes'][DATA.name]==sha(DATA) and summary['hashes'][PROTOCOL.name]==sha(PROTOCOL)
    with np.load(DATA) as z:
        np.testing.assert_array_equal(z['minutes'],[*range(0,61,5),115])
        np.testing.assert_array_equal(z['lags'][0],np.round(z['minutes']*np.log(2)/(60*2.3*.0025))*.0025)
        ref = decode(z['state'][0,0],z['bounds'])
        coarse = decode(z['state'][1,0],z['bounds'])
    saved = json.loads((REVIEW/'tracks.json').read_text())
    assert len(saved)==len(ref)
    for row in saved:
        raw = ref[row['embryo'],row['track']]
        for key in ('early','minute60','mean_rank','duration','ranks','longest_run'):
            np.testing.assert_allclose(raw[key],row[key],rtol=0,atol=2e-15)
        assert raw['truth']==row['truth'] and raw['start']==row['start']
    assert summary['checks']['timestep_class_disagreements']==sum(a['truth']!=coarse[k]['truth'] for k,a in ref.items())
    expected = json.loads((REVIEW/'predictions_and_folds.json').read_text())
    fields = dict(stage=(), early=('early',), duration=('duration',), early_duration=('early','duration'),
                  minute60=('minute60',),bookends=('early','minute60'),
                  bookends_duration=('early','minute60','duration'),mean_rank=('mean_rank',),longest_run=('longest_run',))
    total,maximum = 0,0.
    for endpoint,data in expected.items():
        keys = sorted(key for key,r in ref.items() if r['truth']!='unclassified' and
                      (endpoint!='single_positive' or r['truth']!='DP'))
        saved_p = {(r['embryo'],r['track']):r for r in data['predictions']}
        assert set(keys)==set(saved_p)
        labels = np.array([ref[k]['truth'] for k in keys])
        y = (labels!='EPI' if endpoint=='any_gata6' else labels=='PrE').astype(int)
        assert list(y)==[saved_p[k]['truth'] for k in keys]
        units = np.array([k[0] for k in keys])
        counts = Counter(units)
        w = np.array([1/counts[u] for u in units])
        by_model = {}
        for model,fs in fields.items():
            x = np.array([[ref[k][j] for j in fs] for k in keys])
            p = np.empty(len(y))
            for u in counts:
                test = units==u
                # Second stage has zero data and a separate balanced prior, so its
                # intercept decouples exactly from the observed stage and its slopes.
                p[test] = newton_predict(x,np.zeros(len(y)),y,~test,w)
            error = max(abs(p-[saved_p[k]['p'][model] for k in keys]))
            maximum = max(error,maximum)
            assert error<1e-6
            by_model[model] = np.array([-np.log(np.where(y[units==u],p[units==u],1-p[units==u])).mean()
                                        for u in counts])
            total += len(p)
        gain = by_model['early']-by_model['duration']
        registered = summary['scenarios']['primary']['outcomes'][endpoint]['contrasts']['early_to_duration']
        assert abs(gain.mean()-registered['gain'])<1e-7
        assert int((gain>0).sum())==registered['embryos_improved']
    audit = dict(status='passed',cells=len(ref),scored_cells=sum(r['truth']!='unclassified' for r in ref.values()),
                 probabilities=total,max_probability_error=float(maximum),
                 hashes={f:sha(REVIEW/f) for f in ('summary.json','tracks.json','predictions_and_folds.json')})
    (REVIEW/'audit.json').write_text(json.dumps(audit,indent=2)+'\n')
    print(json.dumps(audit,indent=2))


if __name__=='__main__':
    main()
