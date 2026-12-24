import numpy as np

from benchmarks.stage_response import progenitor_snapshot_noise as s
from benchmarks.stage_response.progenitor_snapshot_noise_score import read_duration
from benchmarks.stage_response.progenitor_fold_forecast import predict


def test_matched_sources_share_realized_measurements():
    m=np.array([[.8,1.2],[1.5,.3]])
    whole,f=s.observe(m,.06,.05,'joint',37,3)
    markers,base_f=s.observe(m,.06,.05,'markers',37,3)
    clean,ligand=s.observe(m,.06,.05,'ligand',37,3)
    assert f==ligand and base_f==.06
    np.testing.assert_array_equal(markers,whole)
    np.testing.assert_array_equal(clean,m)
    m0,f0=s.observe(m,.06,0,'joint',37,3)
    np.testing.assert_array_equal(m0,m)
    assert f0==.06


def test_compiled_balances_agree_for_diverse_inferred_gains():
    p,l=s.parent.parent.model.params(),s.parent.parent.model.ligand()
    pp=np.array([p[k] for k in s.P_NAMES])
    ll=np.array([l[k] for k in s.L_NAMES])
    y=np.array([1.7,.15,.8,.91,.1,1.8,1.1,1.2,.057])
    gains=np.array([1e-10,.4,1.5,1e9])
    np.testing.assert_allclose(s.rhs(y,0.,gains,pp,ll),s.parent.reduced_rhs(0.,y,gains,p,l),
                               rtol=1e-12,atol=1e-13)


def test_duration_recount_keeps_interrupted_runs_separate():
    f=np.full_like(s.T,.062)
    for end in (3,7):
        f[end:end+2]=.047
    assert read_duration(f,1.)==predict(s.T,f,1.,16.)['duration']=='C'
    f[4:8]=.047
    assert read_duration(f,1.)==predict(s.T,f,1.,16.)['duration']=='N'
