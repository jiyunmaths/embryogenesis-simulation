import copy
import json
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose

from embryo.progenitor_formation import (Ensemble, graph_K, initial_profiles, ligand_drift,
    production_bounds, reference_equations, simulate)
from embryo.noise_formation import cell_terms

CFG = json.loads((Path(__file__).parents[1]/'docs/progenitor_formation_protocol.json').read_text())


def small():
    c = copy.deepcopy(CFG)
    c.update(populations=2, fine_step=.005, duration=.2, noise_stop=.1,
             sample_interval=.02, readout_window=.04, readout_times=[.1, .2])
    c['batches'] = [dict(ids=[0, 1], noise_seed=4)]
    return c


def test_initial_profiles_preserve_every_mean_without_clipping():
    initial = initial_profiles(CFG)
    B = production_bounds(CFG['parameters'])
    assert_allclose(initial['x'].mean(-2), np.broadcast_to(CFG['initial_cell'], (3, 24, 4)), atol=1e-15)
    assert (initial['x'] >= 0).all() and (initial['x'] <= B).all()
    assert np.max(abs(initial['directions'])) <= 1.
    assert_allclose(initial['directions'].mean(1), 0., atol=2e-16)
    assert np.array_equal(initial_profiles(CFG)['x'], initial['x'])
    assert np.ptp(initial['x'][2, :, :, 0]) > np.ptp(initial['x'][1, :, :, 0])


def test_transport_is_conservative_and_total_exchange_matched():
    rng = np.random.default_rng(3)
    cfg = small()
    F = rng.uniform(.01, .1, (3, 3, 3, 2, 16))
    N = rng.uniform(.1, 1.8, F.shape)
    rates, flow, q = ligand_drift(cfg, N, F)
    assert_allclose(flow.sum(-1), 0., atol=1e-17)
    assert_allclose(rates.sum(-1), q.sum(-1)-cfg['ligand_parameters']['kdf']*F.sum(-1), atol=1e-16)
    assert_allclose(np.diag(graph_K(cfg, 'ring')), np.diag(graph_K(cfg, 'degree_six')))
    assert_allclose(graph_K(cfg, 'ring').sum(1), 0., atol=1e-16)


def test_array_drift_matches_independent_full_cell_reference():
    cfg = small();initial = initial_profiles(cfg)
    system = Ensemble(cfg, initial, [0, 1])
    oldx, oldF = system.x.copy(), system.F.copy()
    dt = 1e-5
    system.step(dt, np.zeros((2,16,3)), False)
    for ai in [1, 2]:
        for ci, context in enumerate(cfg['contexts']):
            y = np.r_[oldx[ai, 0, ci, 0].ravel(), oldF[ai, 0, ci, 0]]
            ref = reference_equations(cfg, context, y)[0]
            mine = np.r_[(system.x[ai,0,ci,0]-oldx[ai,0,ci,0]).ravel(), system.F[ai,0,ci,0]-oldF[ai,0,ci,0]]/dt
            assert_allclose(mine, ref, atol=5e-11)


def test_shared_reference_jacobian_and_uniform_control():
    cfg = small();initial = initial_profiles(cfg)
    y = np.r_[initial['x'][2, 0].ravel(), initial['F'][2, 0]]
    f, J = reference_equations(cfg, 'shared', y)
    eye = np.eye(len(y))*1e-6
    fd = np.column_stack([(reference_equations(cfg,'shared',y+e)[0]-reference_equations(cfg,'shared',y-e)[0])/2e-6 for e in eye])
    assert_allclose(J, fd, atol=1e-8)
    system = Ensemble(cfg, initial, [0,1])
    for i in range(10):system.step(.001, np.zeros((2,16,3)), True)
    assert system.max_uniform < 1e-12
    assert system.max_shared == 0.


def test_known_two_profile_shared_equilibrium_is_stationary():
    parent = Path(CFG['parent']['root'])
    mixture = json.loads((parent/'mixtures.json').read_text())
    case = next(c for c in mixture if c['variant']=='reference' and c['counts']==[8,8])
    r = next(r for r in case['roots'] if r['stability']=='stable' and r['bands']==[0,1])
    x = np.repeat(r['state'],8,axis=0)
    y = np.r_[x.ravel(),np.full(16,r['ligand'])]
    assert np.max(abs(reference_equations(CFG,'shared',y)[0])) < 1e-13


def test_paired_noise_switch_and_independent_window_accounting():
    cfg=small();d=simulate(cfg,initial_profiles(cfg),cfg['batches'][0])
    assert d['last_noise_on'].tolist()==[[True,False],[True,False]]
    assert not d['last_xi'][:,1].any()
    for ti,t in enumerate(cfg['readout_times']):
        k=round(t/cfg['sample_interval']);w=round(cfg['readout_window']/cfg['sample_interval'])
        assert_allclose(d['window_GN'][:,ti],d['block_GN'][:,k-w:k].mean(1),atol=1e-14)
    assert d['max_budget'].max() < 1e-12
    assert d['max_uniform'].max() < 1e-12
    again=simulate(cfg,initial_profiles(cfg),cfg['batches'][0])
    assert np.array_equal(d['state'],again['state'])
    assert 0 < abs(d['state'][0]-d['state'][1]).max() < .1


def test_brownian_summed_steps_use_the_same_path():
    cfg=small();cfg['omega_levels']=[300.];cfg['initial_amplitudes']=[0.]
    initial=initial_profiles(cfg);system=Ensemble(cfg,initial,[0,1])
    xi1=np.random.default_rng(2).standard_normal((2,16,3));xi2=np.random.default_rng(3).standard_normal((2,16,3))
    dt=.001
    system.step(2*dt,(xi1+xi2)/np.sqrt(2),True)
    x=np.broadcast_to(initial['x'][:,None,None],system.x.shape)
    pg,dg,pn,dn,pr,dr,_=cell_terms(cfg['parameters'],*np.moveaxis(x,-1,0),system.F)
    # At the equilibrium initial F has zero rate, so this directly tests the combined increment.
    expected=x[...,0]+2*dt*(pg-dg)+np.sqrt(dt*(pg+dg)/300)*(xi1+xi2)[None,None,None,...,0]
    assert_allclose(system.x[...,0],expected,atol=1e-14)


def test_projection_accounting_records_actual_correction():
    cfg=small();initial=initial_profiles(cfg);s=Ensemble(cfg,initial,[0,1]);old=s.x.copy()
    xi=np.full((2,16,3),-1e4)
    s.step(.001,xi,True)
    assert s.hits.sum()>0 and s.correction.sum()>0
    assert (s.x>=0).all() and s.all_physical
    assert s.hits[0,0].sum()==0  # noise-off arm is never projected by this noise draw


def test_initial_spread_contains_no_prescribed_opposing_band_cells():
    from embryo.noise_formation import activity_bands
    initial=initial_profiles(CFG);B=production_bounds(CFG['parameters'])
    codes=activity_bands(initial['x'][...,0],initial['x'][...,1],B[:2])
    assert not np.isin(codes,[0,1]).any()


def test_full_short_workflow_and_independent_audit(tmp_path):
    from benchmarks.stage_response.progenitor_formation import run
    from benchmarks.stage_response.progenitor_formation_audit import audit
    cfg=small();cfg.update(sample_interval=.01,readout_window=.02,readout_times=[.05,.1,.15,.2],workers=2)
    protocol=tmp_path/'protocol.json';protocol.write_text(json.dumps(cfg))
    output=tmp_path/'run'
    result=run(protocol,output)
    report=audit(output)
    assert result['numerical_pass'],[c for c in result['checks'] if not c['passed']]
    assert report['passed'],[c for c in report['checks'] if not c['passed']]
    assert report['qualified']
    # A saved per-cell label/summary corruption must be detected even without an artifact hash change.
    changed=json.loads((output/'result.json').read_text())
    changed['rows'][0]['steps'][0]['retained_count']+=1
    (output/'result.json').write_text(json.dumps(changed))
    corrupted=audit(output)
    assert not corrupted['passed']
    assert any(not c['passed'] and c['name'].startswith('retained_count/') for c in corrupted['checks'])
