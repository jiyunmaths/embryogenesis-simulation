"""Check lineage matching and stop gates in the saved-data response review."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest


def test_saved_response_review_matches_ancestry_and_rejects_clock_drift(tmp_path):
    path=Path(__file__).resolve().parents[1]/'archive/study-reviews/2026-10-29-daughter-response/run.py'
    spec=importlib.util.spec_from_file_location('response_workflow_fixture',path)
    run=importlib.util.module_from_spec(spec);spec.loader.exec_module(run)
    run.REPO=tmp_path/'repo';(run.REPO/'docs').mkdir(parents=True)
    root=tmp_path/'run';(root/'daughters').mkdir(parents=True);(root/'snapshots').mkdir()
    c=dict(early_window=1.,effect_floor=.01,numerical_factor=5.,limits=dict(source_clock_log=.01))
    p=dict(config=dict(frozen=c),selected=dict(N_high=dict(mother=10),G_high=dict(mother=12)))
    labels=[[10,-1],[11,-1],[12,-1],[13,-1]];times=np.array([0.,1.,12.]);records=[]
    base=np.array([[9.,8.,.1,.2],[.01,.02,3.,2.],[3.,4.,5.,6.]])
    for branch in ('control','combined'):
        for clock in ('fine','refined'):
            order=[0,1,2,3] if clock=='fine' else [2,0,3,1]
            snapshot=dict(ids=[30+i for i in order],ancestry=[labels[i] for i in order])
            run.write(root/'snapshots'/f'daughters_{branch}_{clock}.json',snapshot)
            for recipient,target0,donor0 in [('N_high',0,2),('G_high',2,0)]:
                target=order.index(target0)
                for state in ('native','sham','crossed'):
                    for pulse in (-1,0,1):
                        y=np.repeat(base[None,...],3,axis=0)
                        if state=='crossed':y[:,:2,target0]=base[:2,donor0]
                        y[:,0,target0]*=np.exp(pulse*times*(.1 if state=='crossed' else .05))
                        y=y[...,order];key=run.case_key(branch,clock,recipient,state,pulse)
                        file=root/'daughters'/f'{key}.npz'
                        np.savez(file,times=times,**{v:y for v in run.VARIANTS})
                        profiles={'0.2/0.8':[([1,1,-1,-1][i]) for i in order]}
                        records.append(dict(branch=branch,clock=clock,recipient=recipient,state=state,pulse=pulse,
                            target=target,passed=True,file=str(file),sha256=run.sha(file),solver_tolerance_log=0.,
                            results={v:dict(profiles=profiles) for v in run.VARIANTS}))
    out=run.evaluate_frozen(root,p,'daughters',records)
    assert out['passed'] and out['source_clock_log']==0 and out['categorical_agreement']
    assert out['cases']==72 and all(e['resolved'] for e in out['effects'])
    # A real source-clock drift must not disappear in ancestry alignment or averaging.
    for r in records:
        if r['clock']=='fine':
            with np.load(r['file']) as z:arrays={k:z[k] for k in z.files}
            for v in run.VARIANTS:arrays[v][:,1,:]*=np.exp(.02)
            np.savez(r['file'],**arrays);r['sha256']=run.sha(r['file'])
    with pytest.raises(AssertionError,match='source-clock'):
        run.evaluate_frozen(root,p,'daughters',records)
