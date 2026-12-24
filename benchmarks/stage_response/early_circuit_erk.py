"""Test future marker expression from early ERK in cells coexpressing both markers."""
import argparse
import json
from collections import Counter
from pathlib import Path

import numpy as np

from benchmarks.stage_response import circuit_sustained_erk as circuit
from benchmarks.stage_response import sustained_erk_gata6 as movie

AGES = (10,20,30,40)
REVIEW = circuit.ROOT/'archive/study-reviews/2026-11-23-early-circuit-erk'
PROTOCOL = circuit.ROOT/'docs/early_circuit_erk_protocol.md'
DATA = circuit.BASE/'early-circuit-sustained-erk-v1'


def snapshot(folder,age):
    return folder/f'age{age}.npz'


def prepare(folder):
    for age in AGES:
        circuit.replay(snapshot(folder,age),age=age)


def support(rows,positive,negative):
    valid = [r for r in rows if r['truth'] in positive|negative]
    pos = {r['embryo'] for r in valid if r['truth'] in positive}
    neg = {r['embryo'] for r in valid if r['truth'] in negative}
    return dict(cells=len(valid),positive_cells=sum(r['truth'] in positive for r in valid),
                negative_cells=sum(r['truth'] in negative for r in valid),
                positive_preparations=len(pos),negative_preparations=len(neg),
                mixed_preparations=len(pos&neg),preparations=len(pos|neg))


def characterize(rows):
    return dict(cells=len(rows),preparations=len({r['embryo'] for r in rows}),
                final=dict(Counter(r['truth'] for r in rows)),
                crossed_median=sum(0<r['duration']<60 for r in rows),
                transition={s:dict(Counter(r['truth'] for r in rows if r['start']==s))
                            for s in sorted({r['start'] for r in rows})})


def evaluate(rows,save_scores=False):
    report = characterize(rows)
    outcomes, details = {},{}
    for name,(pos,neg) in movie.ENDPOINTS.items():
        result = support(rows,pos,neg)
        if min(result['positive_preparations'],result['negative_preparations'])<2:
            result.update(status='insufficient held-out outcome support',gain=None)
        else:
            summary,folds,probs = movie.evaluate(rows,pos,neg,stages=circuit.SINGLE)
            result.update(status='sparse' if result['mixed_preparations']<5 else 'scored',
                          gain=summary['contrasts']['early_to_duration'],models=summary['models'],
                          contrasts=summary['contrasts'])
            if save_scores:
                details[name] = dict(folds=folds,predictions=probs)
        outcomes[name]=result
    report['outcomes']=outcomes
    return report,details


def refinement(fine,coarse):
    assert len(fine)==len(coarse) and all((a['embryo'],a['track'])==(b['embryo'],b['track'])
                                          for a,b in zip(fine,coarse,strict=True))
    return dict(enrollment_disagreements=sum((a['start']=='DP')!=(b['start']=='DP') for a,b in zip(fine,coarse)),
                endpoint_disagreements=sum(a['truth']!=b['truth'] for a,b in zip(fine,coarse)),
                dp_endpoint_disagreements=sum(a['truth']!=b['truth'] and a['start']==b['start']=='DP'
                                              for a,b in zip(fine,coarse)))


def compare_gains(a,b):
    if a['gain'] is None or b['gain'] is None:
        return dict(fine_estimable=a['gain'] is not None,coarse_estimable=b['gain'] is not None,passed=None)
    x,y = a['gain']['gain'],b['gain']['gain']
    return dict(fine=x,coarse=y,passed=bool(np.sign(x)==np.sign(y) and abs(x-y)<=.01))


def score(folder):
    histories,tracks,predictions = {},{},{}
    sources = {}
    for age in AGES:
        path = snapshot(folder,age)
        sources[path.name]=circuit.sha(path)
        with np.load(path) as z:
            if int(z['start_age'])!=age:
                raise ValueError('Incorrect replay age')
            np.testing.assert_array_equal(z['minutes'],circuit.FRAMES)
            np.testing.assert_array_equal(z['ids'],np.arange(24))
            np.testing.assert_array_equal(z['half_lives'],circuit.HALF)
            state,bounds = z['state'],z['bounds']
            errors = z['max_replay_error'].tolist()
        result = {'max_checkpoint_error':errors,'scenarios':{},'refinement':{}}
        for clock,half in enumerate(circuit.HALF):
            levels = []
            for level in (0,1):
                rows = circuit.cell_features(state[level,clock],bounds,'strict')
                dp = [r for r in rows if r['start']=='DP']
                nominal = level==clock==0
                dp_summary,detail = evaluate(dp,save_scores=nominal)
                scenario = {'double_positive':dp_summary}
                if clock==0:
                    scenario['all_cells'],all_detail = evaluate(rows,save_scores=nominal)
                else:
                    scenario['all_cell_counts']=characterize(rows)
                result['scenarios'][f'H{half}_level{level}']=scenario
                if nominal:
                    tracks[age]=rows
                    predictions[age]=dict(double_positive=detail,all_cells=all_detail)
                levels.append(rows)
            gate = refinement(*levels)
            for cohort in (('double_positive','all_cells') if clock==0 else ('double_positive',)):
                a,b = [result['scenarios'][f'H{half}_level{lv}'][cohort]['outcomes'] for lv in (0,1)]
                gate[cohort]={k:compare_gains(v,b[k]) for k,v in a.items()}
            result['refinement'][f'H{half}']=gate
        histories[age]=result
    sources.update({p.name:circuit.sha(p) for p in (Path(__file__),Path(circuit.__file__),
                    Path(movie.__file__),PROTOCOL)})
    REVIEW.mkdir(parents=True,exist_ok=True)
    for filename,obj in [('summary',dict(ages=histories,hashes=sources)),
                         ('tracks',tracks),('predictions',predictions)]:
        (REVIEW/f'{filename}.json').write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')
    for age,result in histories.items():
        dp = result['scenarios']['H2.3_level0']['double_positive']
        print(age,dp['cells'],dp['final'],dp['outcomes']['any_gata6']['gain'])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=['replay','score'])
    parser.add_argument('--data',type=Path,default=DATA)
    args=parser.parse_args()
    (prepare if args.action=='replay' else score)(args.data)
