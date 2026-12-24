import importlib.util
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from embryo.reference_streaming import (InternalAudit, integrate_native, reference_adapter,
                                       reference_diagonal, reference_equations)


def test_diagonal_is_exact_and_does_not_retain_a_matrix_per_call():
    import gc
    import tracemalloc
    values = np.linspace(-2.,3.,32)
    np.testing.assert_array_equal(reference_diagonal(values),np.diag(values))
    tracemalloc.start()
    try:
        gc.collect();before=tracemalloc.get_traced_memory()[0]
        for _ in range(10000):
            diagonal=reference_diagonal(values)
        del diagonal
        gc.collect();after=tracemalloc.get_traced_memory()[0]
        assert after-before < 128*1024
    finally:
        tracemalloc.stop()


def test_scoped_equation_copy_leaves_original_numpy_and_rhs_unchanged():
    fixture=load_fixture();R=fixture.load('run').R
    rng=np.random.default_rng(1201)
    v=rng.uniform(.2,2.,(2,4));g=rng.uniform(.01,.2,(2,4,4))
    g=g+g.transpose(0,2,1)
    for graph in g:np.fill_diagonal(graph,0.)
    geo=R.REF.Geometry(dict(times_0=np.array([0.,1.]),ids_0=np.arange(4),volumes_0=v,graphs_0=g),0)
    c=dict(alpha=10.,K=.9,eta=.1,theta=.5,tau_g=.1,tau_f=.1,length_squared=.4531189267839659)
    original_diag=np.diag
    old=R.REF.equations(geo,.1*v[0],.05*v[0],c)
    new=reference_equations(R)(geo,.1*v[0],.05*v[0],c)
    for t in (0.,.31,1.):
        state=rng.uniform(.01,2.,15)
        for a,b in zip(old,new):np.testing.assert_array_equal(a(t,state),b(t,state))
    assert np.diag is original_diag and R.REF.np is np


def load_fixture():
    path = Path(__file__).with_name('test_regulatory_impulse.py')
    spec = importlib.util.spec_from_file_location('streaming_fixtures', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize('method', ['Radau', 'BDF'])
def test_same_internal_trace_and_breakpoint_convention(method):
    def rhs(t, y):
        return np.array([-.7*y[0], -3*y[1], y[0]-y[2], y[0], y[2], 0.])
    J = np.array([[-.7,0,0,0,0,0], [0,-3,0,0,0,0], [1,0,-1,0,0,0],
                  [1,0,0,0,0,0], [0,0,1,0,0,0], [0,0,0,0,0,0.]])
    initial = np.array([2., 3., 1., 0., 0., 0.])
    kwargs = dict(rtol=1e-12, atol=np.full(6,1e-14), max_step=.017)
    old = solve_ivp(rhs, (0.,1.), initial, method=method, jac=lambda t,y:J,
                    dense_output=True, **kwargs)
    # Exact internal boundaries exercise BDF's right-interval convention.
    times = np.sort(np.r_[old.t, (old.t[:-1]+old.t[1:])/2])
    actual, audit, counters = integrate_native(rhs, lambda t,y:J, times, initial,
        method, kwargs['rtol'], kwargs['atol'], kwargs['max_step'], 1.)
    np.testing.assert_array_equal(actual, old.sol(times).T)
    assert counters == [old.nfev, old.njev, old.nlu]
    reference_audit = InternalAudit(1,1.)
    for t,y in zip(old.t,old.y.T):
        reference_audit.observe(t,y)
    assert audit.record() == reference_audit.record()


@pytest.mark.parametrize('method', ['Radau', 'BDF'])
def test_negative_internal_amount_is_detected_between_positive_observations(method):
    def rhs(t,y):
        return np.array([4*np.pi*np.cos(2*np.pi*t),0.,0.,0.,0.,0.])
    # N(0)=N(1)=1 but N(0.75)=-1; checking only requested times would miss it.
    with pytest.raises(FloatingPointError,match='internal state'):
        integrate_native(rhs,lambda t,y:np.zeros((6,6)), np.array([0.,1.]),
                         np.array([1.,1.,1.,0.,0.,0.]),method,1e-10,
                         np.full(6,1e-12),.02,1.)


def test_audit_keeps_worst_internal_budget_not_last_or_native_only():
    audit = InternalAudit(1,1.)
    for t,Q in [(0.,1.),(.5,1.25),(1.,1.)]:
        audit.observe(t,np.array([1.,1.,Q,0.,0.,0.]))
    assert audit.record()['max_budget'] == .25
    assert audit.record()['worst_budget_time'] == .5
    assert audit.record()['internal_states_checked'] == 3
    assert audit.record()['retained_internal_states'] == 1


@pytest.mark.parametrize('method', ['Radau','BDF'])
def test_full_division_worker_matches_archived_output(tmp_path,monkeypatch,method):
    fixture = load_fixture()
    old = fixture.load('run')
    source,root,_,_ = fixture.synthetic_source(old,tmp_path)
    monkeypatch.setattr(old.R,'SOURCE',source)
    monkeypatch.setattr(old,'ROOT',root)
    job = next(j for j in old.design() if j['key']==f'fine_tiny_{method}_tighter')
    result = old.solve(job)
    alternate = tmp_path/'streamed';alternate.mkdir()
    (alternate/'protocol.json').write_bytes((root/'protocol.json').read_bytes())
    monkeypatch.setattr(old,'ROOT',alternate)
    history = old.R.read(source/job['source']/'history.json')
    ligand = np.array(history[0]['paths']['2']['amounts'])[0,2].sum()
    reports = []
    monkeypatch.setattr(old.R,'integrate',reference_adapter(old.R,ligand,reports))
    recovered = old.solve(job)
    assert result['passed'] and recovered['passed']
    for key in ('errors','checks','nfev','njev','nlu','native_knots','matched_records'):
        assert recovered[key] == result[key]
    assert len(reports) == 32
    with np.load(root/job['key']/'native.npz') as a, np.load(alternate/job['key']/'native.npz') as b:
        for key in a.files:
            np.testing.assert_array_equal(a[key],b[key])
    for name in ('impulse.json','samples.json'):
        assert (root/job['key']/name).read_bytes() == (alternate/job['key']/name).read_bytes()
