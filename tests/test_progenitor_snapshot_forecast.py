import numpy as np
from benchmarks.stage_response import progenitor_snapshot_forecast as s
from embryo.noise_formation import ligand_production

def test_steady_erk_satisfies_full_rate_across_inputs():
    p=s.parent.model.params()
    r,gain=np.array([.1,.5,2.,3.,4.]),np.array([1.,.8,1.,1.2,2.])
    f=np.array([0.,.02,.05,.1,2.])
    e=s.steady_erk(r,f,gain,p)
    rate=gain*p['va']*r*f/(f+p['Kd'])*(1-e)/(p['Ka']+1-e)-p['vin']*e/(p['Ki']+e)
    assert np.all((e>=0)&(e<1))
    np.testing.assert_allclose(rate,0,atol=1e-12)

def test_exact_marker_snapshot_recovers_original_gain_at_coactive_root():
    cfg=s.parent.model.parent_cfg()
    g,n=cfg['initial_cell'][:2]
    gain,edge=s.infer_gains(np.array([[g,n]]),cfg['initial_ligand'],cfg['parameters'])
    np.testing.assert_allclose(gain,1.,atol=1e-8)
    assert not edge[0]

def test_fixed_secretion_initial_and_asymptotic_conditions():
    l=s.parent.model.ligand()
    n=np.array([.1,.3,1.7])
    curve=s.fixed_source(n,.06,l)
    assert np.isclose(curve[0],.06)
    assert np.isclose(curve[-1],np.mean(ligand_production(l,n))/l['kdf'])
    assert np.all(np.diff(curve)<=0)
