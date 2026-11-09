import importlib.util
from pathlib import Path
import numpy as np

PATH=Path(__file__).parents[1]/'benchmarks/stage_response/bounded_response.py'
spec=importlib.util.spec_from_file_location('bounded_response',PATH)
b=importlib.util.module_from_spec(spec);spec.loader.exec_module(b)


def test_reused_trajectory_matches_independent_endpoint_integrations():
    cfg=b.bridge.read(b.CONFIG)
    g=dict(y0=np.array([1.,8.,4.,.1,4.5]),hours=2.)
    times=np.array([.1,.5,2.])
    for r in [.001,1.]:
        cached=b.integrate(g,r,times,cfg)
        for i,t in enumerate(times):
            direct=b.integrate(g,r,np.array([t]),cfg,'Radau')[-1]
            assert np.max(abs(cached[i]-direct))/10 < cfg['limits']['state_scaled']
            assert b.fraction(cached[i])[0]==b.fraction(direct)[0]


def test_grid_loss_excludes_held_litter_and_weights_litters_equally():
    rng=np.random.default_rng(190)
    pred=rng.random((4,3,5,2));observed=rng.random((4,2))
    original=b.losses(pred,[0,1,2],observed)
    reference=np.array([[np.mean([(pred[e,i,j,a]-observed[e,a])**2 for e in [0,1,2] for a in range(2)])
                          for j in range(5)] for i in range(3)])
    np.testing.assert_allclose(original,reference,rtol=0,atol=1e-15)
    observed[3]=[999,-999];pred[3]=10000
    np.testing.assert_array_equal(original,b.losses(pred,[0,1,2],observed))


def test_endpoint_readout_accepts_pure_classes_and_preserves_intermediates():
    states=np.array([9.9,.1,5.,.001,5.,5.,5.])
    assert b.fraction(states)[0]==1/3
    assert b.fraction(np.array([10.,0.,10.]))[0]==1.
    assert b.fraction(np.array([0.,10.,0.]))[0]==0.


def test_tied_grid_choice_is_deterministic_and_central():
    assert b.choose_grid(np.ones((33,33)))==(16,16)
    loss=np.ones((5,5));loss[0,0]=0;loss[4,4]=0
    assert b.choose_grid(loss)==(0,0)


def test_small_family_grid_retains_matched_control_and_nested_embryos(tmp_path):
    cfg=b.bridge.read(b.CONFIG);cfg.update(grid_size=3,rate_bounds=[.02,.03],reception_bounds=[.01,1.])
    cells=[];records=[]
    for e in ['A','B']:
        for embryo in range(2):
            records.append(dict(Experiment=e,exposure_hours=2.))
            for i,(n,g,label) in enumerate([(1,1,'DN'),(5,5,'DP'),(1,5,'PRE'),(5,1,'EPI')]):
                cells.append(dict(Experiment=e,Embryo_ID=e+str(embryo),Cell_ID=str(i),Xpoint='sp',
                                  **{'CH5.ebLogCor':n,'CH4.ebLogCor':g,'Identity.km':label}))
    meta=b.family(('tiny','B',(.5,.5)),cells,records,['A','B'],cfg,tmp_path)
    assert meta['training']==['A']
    with np.load(tmp_path/'tiny.npz') as d:
        assert d['predicted'].shape==(2,3,3,2)
        np.testing.assert_array_equal(d['predicted'][:,:,-1,0],d['predicted'][:,:,-1,1])
        np.testing.assert_array_equal(d['predicted'][0],d['predicted'][1])
        np.testing.assert_array_equal(d['initial'],[.25,.25])
