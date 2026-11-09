import importlib.util
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr

P=Path(__file__).parents[1]/'benchmarks/stage_response/transient_feasibility.py'
spec=importlib.util.spec_from_file_location('transient_feasibility',P)
t=importlib.util.module_from_spec(spec);spec.loader.exec_module(t)


def test_compiled_correlations_match_scipy_and_existing_near_tie_rule():
    rng=np.random.default_rng(171)
    for n in [8,26,28]:
        x=rng.uniform(0,10,n);y=rng.uniform(0,5,n)
        x[:3]=[1.,1.,1.+.5e-6];y[:2]=2.
        assert abs(t.rank_corr(x,y,0)-spearmanr(x,y).statistic)<1e-14
        assert abs(t.rank_corr(x,y,1e-6)-t.jm.rho(x,y,1e-6))<1e-14
    x=np.ones(8)
    assert np.isnan(t.rank_corr(x,x,0))


def test_component_and_joint_feasibility_reject_tradeoff():
    target=np.zeros((2,2,2));initial=np.zeros(2)
    p=np.zeros((2,1,2,2,3));p[...,2]=1
    p[:,:,0,:,0]=.15  # passes ranks, fails fractions
    p[:,:,1,:,1]=.3   # passes fractions, fails ranks
    score,frac,corr,valid=t.scores(p,initial,target,initial,[0,1])
    np.testing.assert_allclose(score,[[1.5,1.5]])
    assert not np.any(score<=1) and np.any(frac<=1) and np.any(corr<=1)
    p[1,0,0,0,2]=0
    assert np.isinf(t.scores(p,initial,target,initial,[0,1])[0][0,0])


def test_minimax_selection_cannot_see_omitted_targets():
    rng=np.random.default_rng(19);p=rng.random((4,3,4,2,3));p[...,2]=1
    target=rng.random((4,2,2));init=np.zeros(4)
    before=t.scores(p,init,target,init,[0,1,2])[0]
    target[3]=1000;p[3]=-999
    np.testing.assert_array_equal(before,t.scores(p,init,target,init,[0,1,2])[0])


def test_refined_grid_contains_old_grid_and_early_transients():
    cfg=t.b.read(t.CONFIG);k,r=t.grids(cfg)
    assert len(k)==98 and k[0]==.0002 and k[-1]==1
    for old in np.geomspace(.02,1,33):assert np.any(np.isclose(k,old,rtol=1e-14,atol=0))
    for old in np.geomspace(.0001,1,33):assert np.any(np.isclose(r,old,rtol=1e-14,atol=0))
    assert np.any(np.isclose(r,.75))


def test_fused_observables_match_independent_formulas():
    cfg=t.b.read(t.CONFIG);g=dict(y0=np.array([1.,8.,2.,6.,4.,3.,5.,.1,4.,.2,2.,1.,4.]))
    states=t.br.integrate(g,.6,np.array([.01,.1,1.]),cfg);nc,gc=t.b.model_cuts()
    got=t.observables(states,nc,gc,10)
    np.testing.assert_array_equal(got[:,0],t.br.fraction(states))
    for row,actual in zip(states,got):
        n=(len(row)-1)//2;raw=t.jm.rho(row[:n],row[n:2*n]);tied=t.jm.rho(row[:n],row[n:2*n],1e-6)
        assert abs(raw-actual[1])<1e-14
        expected=(np.ptp(row[:n])/10>1e-5 and np.ptp(row[n:2*n])/10>1e-5 and tied is not None and abs(raw-tied)<=.05)
        assert bool(actual[2])==expected
