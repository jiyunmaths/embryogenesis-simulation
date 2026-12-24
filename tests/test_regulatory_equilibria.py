"""Physical steady reduction, full spectra and real saved-output audit."""
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest
from scipy.optimize._numdiff import approx_derivative
from scipy.linalg import expm
from embryo.regulatory_equilibria import FrozenEquilibria,local_passage


def snapshot(n=4):
    v=np.linspace(.8,1.2,n);y=np.tile([[9.,.1],[.01,3.],[4.,4.5]],(1,n//2))
    return dict(addresses=[format(i,f'0{n//2}b') for i in range(n)],ids=list(range(n)),time=24.,
        volumes=v.tolist(),conductance=(10.*(np.ones((n,n))-np.eye(n))).tolist(),
        secretion=(.1*v).tolist(),uptake=(.05*v).tolist(),
        config=dict(eta=.1,theta=.5,alpha=10.,K=.9,tau_g=.1,tau_f=.1,length_squared=.4),
        amounts=(y*np.array([v,v,.1*v])).tolist())


def settings():return json.loads(Path('docs/cue_equilibria_config.json').read_text())


def test_transport_response_is_not_normalized_and_reduced_jacobian_is_exact():
    s=snapshot();s['secretion']=(1.3*np.asarray(s['secretion'])).tolist();m=FrozenEquilibria(s)
    np.testing.assert_allclose(m.H@m.W,np.diag(s['secretion']),rtol=1e-12,atol=1e-13)
    np.testing.assert_allclose(m.W.sum(1),1.3,rtol=1e-12)
    z=np.log([8.8,.1,9.1,.2]);fd=approx_derivative(m.reduced,z,method='3-point')
    np.testing.assert_allclose(m.reduced_jacobian(z),fd,rtol=1e-6,atol=1e-8)
    y=m.lift(np.exp(z));full=m.dynamics(y)
    np.testing.assert_allclose(full[m.n:],0.,atol=2e-11)
    np.testing.assert_allclose(full[:m.n],m.reduced(z),rtol=1e-12)


def test_intermediate_equilibrium_is_verified_with_full_tissue_spectrum():
    m=FrozenEquilibria(snapshot());c=settings();y,eig,d=m.candidate(m.intermediate_seed(),c)
    assert d['accepted'] and d['steady'] and d['local_spectrum']=='unstable'
    assert len(eig)==3*m.n and d['unstable_modes']==m.n-1
    assert all(np.all(np.array(v)==0) for v in d['profiles'].values())
    assert d['full_root_difference']<c['root_pair_log_limit']
    off=y.copy();off[0]*=1.1;diag,_,_=m.diagnostics(off,c);assert not diag['steady']


def test_failed_search_is_recorded_without_retry_or_clipping():
    m=FrozenEquilibria(snapshot());c=dict(settings(),root_max_evaluations=1)
    y,e,d=m.candidate(np.array([8.8,.1,9.1,.2]),c)
    assert not d['accepted'] and 'failure' in d
    with pytest.raises(ValueError,match='physical N interval'):m.candidate(np.zeros(m.n),settings())


def test_local_linear_prediction_and_ineligible_window():
    m=FrozenEquilibria(snapshot());c=settings();y,eig,d=m.candidate(m.intermediate_seed(),c)
    _,_,J=m.diagnostics(y,c);Jrel=J*y[None,:]/y[:,None]
    values,vectors=np.linalg.eig(Jrel);ix=np.argmax(values.real);delta=1e-5*vectors[:,ix].real
    t=np.linspace(12.,14.,41);trace=np.array([y*(1+expm(Jrel*(x-12.))@delta) for x in t])
    p=local_passage(m,y,t,trace,c);assert p['eligible'] and p['consistent'] and p['departing'] and p['relative_prediction_error']<1e-6
    far=local_passage(m,y,t,trace*2.,c);assert not far['eligible']
    with pytest.raises(ValueError,match='Uniform'):local_passage(m,y,t+np.linspace(0,.1,len(t))**2,trace,c)


def test_spawned_analysis_and_complete_independent_audit(tmp_path):
    repo=Path(__file__).resolve().parents[1];stage=repo/'archive/study-runs/2026-11-05-cue-equilibria'
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    r=subprocess.run([sys.executable,str(stage/'selftest.py'),str(tmp_path/'study')],cwd=repo,env=env,capture_output=True,text=True)
    assert r.returncode==0,r.stdout+r.stderr
    a=json.loads((tmp_path/'study/assessment.json').read_text());assert a['total_roots']==64
    assert all(r['qualified'] for r in a['intermediate_references'])
    assert (tmp_path/'study/results/mutation.failure.json').exists()
