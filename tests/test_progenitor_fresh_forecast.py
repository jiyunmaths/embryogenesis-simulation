import numpy as np

from benchmarks.stage_response.progenitor_fold_forecast import longest_below, predict
from benchmarks.stage_response.progenitor_fresh_forecast import formation_block
from benchmarks.stage_response import progenitor_repair as model
from embryo.communication_formation import P_NAMES, L_NAMES
from embryo.noise_formation import cell_terms, ligand_production


def test_a_return_to_the_fold_separates_two_excursions():
    t = np.arange(5.)
    assert longest_below(t, np.array([1.,-1.,0.,-1.,1.]), 0.) == 1.5
    assert longest_below(t, np.ones(5), 0.) == 0.
    assert longest_below(t,-np.ones(5), 0.) == 4.


def test_transient_low_ligand_keeps_three_forecasts_distinct():
    r = predict(np.arange(3.), np.array([.062,.050,.062]), 1., 16.)
    assert r['ever_N'] and r['duration'] == r['final'] == 'C'


def test_fresh_shared_formation_matches_original_equations():
    cfg = model.parent_cfg()
    p, l = cfg['parameters'], cfg['ligand_parameters']
    rng = np.random.default_rng(31)
    x = np.tile(cfg['initial_cell'],(16,1))*rng.uniform(.6,1.2,(16,4))
    actual = x.copy()
    F = expected_F = cfg['initial_ligand']
    dt = cfg['fine_step']
    noise = rng.normal(size=(4,16,3))
    got = formation_block(actual,F,dt,noise,True,np.array([p[k] for k in P_NAMES]),np.array([l[k] for k in L_NAMES]))
    for draw in noise:
        pg,dg,pn,dn,pr,dr,de = cell_terms(p,*x.T,expected_F)
        expected_F += dt*(ligand_production(l,x[:,1]).mean()-l['kdf']*expected_F)
        prod,loss = np.column_stack([pg,pn,pr]),np.column_stack([dg,dn,dr])
        x[:,:3] = np.maximum(0,x[:,:3]+dt*(prod-loss)+np.sqrt(dt*(prod+loss)/100)*draw)
        x[:,3] = np.clip(x[:,3]+dt*de,0,1)
    np.testing.assert_allclose(actual,x,rtol=0,atol=1e-14)
    assert abs(got-expected_F)<1e-14
