"""Finite input delivery and withdrawal semantics, equations and real workflow."""
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.optimize._numdiff import approx_derivative

from embryo.regulatory_cue import equations,initial_state,solve,folds,VARIANTS
from embryo.regulatory_response import network


def snapshot(n=2):
    v=np.linspace(.8,1.2,n);y=np.tile([[9.,.1],[.01,3.],[4.,4.5]],(1,n//2))
    return dict(addresses=[format(i,f'0{n//2}b') for i in range(n)],ids=list(range(n)),time=24.,
        volumes=v.tolist(),conductance=(10.*(np.ones((n,n))-np.eye(n))).tolist(),
        secretion=(.1*v).tolist(),uptake=(.05*v).tolist(),
        config=dict(eta=.1,theta=.5,alpha=10.,K=.9,tau_g=.1,tau_f=.1,length_squared=.4),
        amounts=(y*np.array([v,v,.1*v])).tolist())


def settings():
    c=json.loads(Path('docs/sustained_cue_config.json').read_text())
    return dict(c,cue_duration=.1,recovery_duration=.1,interval=.01,delivery_start=.02,final_window=.05)


def test_folds_are_stationary_turns():
    np.testing.assert_allclose(folds(10.,.9),[2.08811879165172,5.174550118935683],rtol=1e-13)


def test_rhs_jacobian_formulations_and_finite_exchange_conservation():
    s=snapshot();c=settings();m=network(s);size=3*m.n
    for case in ('high','low','native'):
        for variant in ('Radau_tighter','concentration_Radau_tighter'):
            y=initial_state(s,c,case,variant);rhs,jac,out,C=equations(s,c,case,variant,True)
            fd=approx_derivative(lambda state:rhs(0.,state),y,method='3-point')
            np.testing.assert_allclose(jac(0.,y),fd,rtol=2e-6,atol=2e-6)
            off=equations(s,c,case,variant,False)[0]
            delta=(rhs(0.,y)-off(0.,y))*out
            np.testing.assert_allclose(delta[2*m.n:size].sum()+delta[size+3],0.,atol=1e-12)
            np.testing.assert_allclose(delta[size+4],delta[2*m.n:size].sum(),atol=1e-12)
            if case!='native':assert delta[size+3]!=0.
    a=initial_state(s,c,'high','Radau_tighter');b=initial_state(s,c,'high','concentration_Radau_tighter')
    arhs,ajac,aout,C=equations(s,c,'high','Radau_tighter',True)
    brhs,bjac,bout,C=equations(s,c,'high','concentration_Radau_tighter',True)
    np.testing.assert_allclose(arhs(0.,a),brhs(0.,b)*bout,rtol=1e-14,atol=1e-13)
    np.testing.assert_allclose(ajac(0.,a),bjac(0.,b)*bout[:,None]/bout[None,:],rtol=1e-14,atol=1e-13)


def test_withdrawal_has_no_reset_and_all_variants_balance():
    s=snapshot();c=settings();results=[solve(s,c,'high',v) for v in VARIANTS]
    for r in results:
        assert r['metadata']['budget_error']<1e-10 and r['metadata']['minimum_amount']>0
        ix=np.flatnonzero(r['internal_times']==c['cue_duration']);assert len(ix)==2
        np.testing.assert_array_equal(r['internal_amount_states'][ix[0]],r['internal_amount_states'][ix[1]])
        post=r['times']>=c['cue_duration'];R=r['budgets'][post,3];T=r['budgets'][post,4]
        np.testing.assert_allclose(R,R[0],rtol=1e-13);np.testing.assert_allclose(T,T[0],rtol=1e-13)
        assert np.max(abs(np.log(r['concentrations']/results[0]['concentrations'])))<1e-5
        assert r['budgets'][10,3]<r['budgets'][0,3] # finite stock changed, no clamp


def test_native_sham_is_exact_and_low_cue_absorbs():
    s=snapshot();c=settings()
    a=solve(s,c,'native','Radau_tighter');b=solve(s,c,'sham','Radau_tighter')
    for name in ('times','concentrations','budgets','internal_times','internal_amount_states'):
        np.testing.assert_array_equal(a[name],b[name])
    r=solve(s,c,'low','Radau_tighter');assert r['budgets'][10,3]>r['budgets'][0,3]
    assert r['budgets'][10,4]<0 # signed ligand removal is recorded


def test_spawned_workflow_and_full_saved_array_audit(tmp_path):
    repo=Path(__file__).resolve().parents[1];stage=repo/'archive/study-runs/2026-11-05-sustained-cue'
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    result=subprocess.run([sys.executable,str(stage/'selftest.py'),str(tmp_path/'study')],cwd=repo,env=env,text=True,capture_output=True)
    assert result.returncode==0,result.stdout+result.stderr
    a=json.loads((tmp_path/'study/assessment.json').read_text());assert a['integrations']==80 and a['qualified_contexts']==8
    assert (tmp_path/'study/results/mutation.failure.json').exists()
