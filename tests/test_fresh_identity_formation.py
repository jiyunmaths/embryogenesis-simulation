"""Short manufactured checks of fresh-noise formation, without a production run."""
import copy
import json
from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose

from embryo.fresh_identity_formation import (Ensemble,homogeneous_reference,
    initial_arrays,simulate,validate)
from embryo.formation_feedback_control import ARMS,simulate as old_simulate,reference as old_reference
from embryo.noise_formation import cell_terms,ligand_production

ROOT=Path(__file__).parents[1]
PROTOCOL=json.loads((ROOT/'docs/fresh_identity_protocol.json').read_text())


def manufactured():
    cfg=dict(PROTOCOL['formation'],parameters=copy.deepcopy(PROTOCOL['parameters']),
         ligand_parameters=copy.deepcopy(PROTOCOL['ligand_parameters']),initial_cell=PROTOCOL['initial_cell'])
    cfg.update(cells=6,populations=2,fine_step=.0001,duration=.04,noise_stop=.02,
        sample_interval=.001,readout_times=[.02,.03,.04],readout_window=.002)
    batch=dict(ids=[0,1],noise_seed=20261114101,bridge_seed=20261114201)
    return cfg,batch


def old_cfg(cfg):
    return dict(cfg,arms=ARMS,context='shared',references=dict(rtol=1e-11,atol=1e-13))


def test_exact_noise_on_paths_against_existing_qualified_intact_kernel():
    cfg,batch=manufactured();actual=simulate(cfg,batch)
    initial=initial_arrays(cfg,batch['ids']);expected=old_simulate(old_cfg(cfg),initial,batch)
    assert actual['times'][0]==0 and np.array_equal(actual['times'][1:],expected['times'])
    # Old kernel's intact arm0 is compared, not its two kinetic interventions.
    for key in ['state','ligand','block_GN','production','degradation']:
        assert np.array_equal(actual[key][:,1:,0],expected[key][:,:,0]),key
    for key in ['window_GN','old_state','old_ligand']:
        assert np.array_equal(actual[key][:,:,0],expected[key][:,:,0]),key
    for key in ['last_xi','last_bridge','last_noise_on','steps','dt']:
        assert np.array_equal(actual[key],expected[key]),key
    for key in ['hits','correction','upper_hits']:
        assert np.array_equal(actual[key][:,0],expected[key][:,0]),key


def test_exact_noise_off_control_against_existing_noise_disabled_kernel():
    cfg,batch=manufactured();actual=simulate(cfg,batch)
    initial=initial_arrays(cfg,batch['ids']);expected=old_simulate(old_cfg(cfg),initial,batch,noise=False)
    for key in ['state','ligand','block_GN','production','degradation']:
        assert np.array_equal(actual[key][:,1:,1],expected[key][:,:,0]),key
    for key in ['window_GN','old_state','old_ligand']:
        assert np.array_equal(actual[key][:,:,1],expected[key][:,:,0]),key
    assert not actual['hits'][:,1].any() and not actual['correction'][:,1].any()
    assert not actual['max_noiseoff_cell_spread'].any()
    assert not actual['max_noiseoff_preparation_spread'].any()
    assert actual['max_noiseoff_root_motion'].max()<1e-12


def test_front_samples_budget_origin_all_cell_bookkeeping_and_window_quadratures():
    cfg,batch=manufactured();data=simulate(cfg,batch);n=cfg['cells']
    assert data['state'].shape==(2,41,2,2,6,4)
    assert data['initial_total'].shape==(2,2)
    assert np.array_equal(data['state'][:,0],np.broadcast_to(cfg['initial_cell'],(2,2,2,n,4)))
    for key in ['production','degradation','integral_GN','block_GN']:assert not data[key][:,0].any()
    Q=data['ligand'].sum(-1);balance=Q-data['initial_total'][None,None]-data['production']+data['degradation']
    assert abs(balance).max()<2e-14 and data['max_budget'].max()<1e-12
    assert not data['max_shared'].any() and data['all_physical'].all()
    assert np.array_equal(data['final_state'],data['state'][:,-1])
    assert np.array_equal(data['final_production'],data['production'][:,-1])
    assert np.array_equal(data['cell_steps'],data['steps']*n)
    for wi,t in enumerate(cfg['readout_times']):
        hi=round(t/cfg['sample_interval']);lo=round((t-cfg['readout_window'])/cfg['sample_interval'])
        window=(data['integral_GN'][:,hi]-data['integral_GN'][:,lo])/cfg['readout_window']
        assert_allclose(window,data['window_GN'][:,wi],atol=3e-14,rtol=0)
        block=data['block_GN'][:,lo+1:hi+1].mean(1)
        assert_allclose(block,data['window_GN'][:,wi],atol=3e-14,rtol=0)


def test_stored_last_update_replays_the_independent_raw_brownian_increments():
    cfg,batch=manufactured();data=simulate(cfg,batch)
    rng=np.random.Generator(np.random.PCG64(batch['noise_seed']));bridge=np.random.Generator(np.random.PCG64(batch['bridge_seed']))
    last=None
    for k in range(round(cfg['noise_stop']/(2*cfg['fine_step']))):
        xi=rng.standard_normal((2,6,3));zeta=bridge.standard_normal((2,6,3));last=(xi,zeta)
    assert np.array_equal(data['last_xi'][1,0],last[0])
    assert np.array_equal(data['last_bridge'][0],last[1])
    assert np.array_equal(data['last_xi'][0,0],(last[0]-last[1])/np.sqrt(2))
    assert data['last_noise_on'][:,0].all() and not data['last_noise_on'][:,1:].any()
    assert not data['last_xi'][:,1:].any() and not data['last_bridge'][1:].any()
    for ri,dt in enumerate(data['dt']):
        for wi,t in enumerate(cfg['readout_times']):
            x=data['old_state'][ri,wi].copy();F=data['old_ligand'][ri,wi]
            pg,dg,pn,dn,pr,dr,de=cell_terms(cfg['parameters'],*np.moveaxis(x,-1,0),F)
            y=np.empty_like(x)
            for j,(P,D) in enumerate([(pg,dg),(pn,dn),(pr,dr)]):
                y[...,j]=x[...,j]+dt*(P-D)
                if data['last_noise_on'][ri,wi]:
                    y[0,...,j]+=np.sqrt(dt*(P[0]+D[0])/cfg['omega'])*data['last_xi'][ri,wi,...,j]
            y[...,3]=x[...,3]+dt*de
            np.maximum(y,0.,out=y);np.minimum(y[...,3],1.,out=y[...,3])
            q=ligand_production(cfg['ligand_parameters'],x[...,1])
            ff=F+dt*(q.mean(-1,keepdims=True)-cfg['ligand_parameters']['kdf']*F)
            index=round(t/cfg['sample_interval'])
            assert_allclose(y,data['state'][ri,index],atol=3e-15,rtol=0)
            assert np.array_equal(ff,data['ligand'][ri,index])


def test_projection_diagnostics_do_not_clip_upper_GNR_or_hide_noiseoff_corrections():
    cfg,batch=manufactured();initial=initial_arrays(cfg,batch['ids']);system=Ensemble(cfg,initial)
    system.x[0,0,0,:3]=[4.,3.,7.]
    system.x[1,0,0,3]=1.1
    system.step(1e-8,np.zeros((2,6,3)),False)
    assert system.x[0,0,0,0]>system.B[0]
    assert system.upper_hits[0,0,0]>0
    assert system.x[1,0,0,3]==1 and system.hits[1,0,3]==1
    assert system.correction[1,0,3]>0


def test_homogeneous_adaptive_reference_matches_full_existing_noiseoff_system():
    cfg,batch=manufactured();cfg['initial_cell']=[.8,1.2,2.,.25]
    initial=initial_arrays(cfg,batch['ids']);trajectories={}
    for method in ['BDF','Radau']:
        reduced=homogeneous_reference(cfg,method)
        full=old_reference(old_cfg(cfg),initial,0,'intact',method);y=np.asarray(full['state']);n=cfg['cells']
        assert np.array_equal(reduced['times'],full['times'])
        assert_allclose(y[:,:4*n].reshape(len(y),n,4),np.broadcast_to(reduced['state'][:,:4,None],(len(y),4,n)).transpose(0,2,1),atol=3e-11,rtol=0)
        assert_allclose(y[:,4*n:5*n],np.broadcast_to(reduced['state'][:,4,None],(len(y),n)),atol=3e-12,rtol=0)
        assert_allclose(y[:,-2:],reduced['state'][:,-2:],atol=3e-12,rtol=0)
        assert abs(n*reduced['state'][:,4]-reduced['initial_amount']-reduced['state'][:,7]+reduced['state'][:,8]).max()<1e-14
        trajectories[method]=reduced['state']
    assert_allclose(trajectories['BDF'],trajectories['Radau'],atol=3e-11,rtol=0)


def test_invalid_clocks_condition_order_and_batch_membership_rejected():
    cfg,batch=manufactured();bad=copy.deepcopy(cfg);bad['conditions'].reverse()
    with pytest.raises(ValueError):validate(bad)
    bad=copy.deepcopy(cfg);bad['noise_stop']=.0201
    with pytest.raises(ValueError):validate(bad)
    with pytest.raises(ValueError):simulate(cfg,dict(batch,ids=[0,0]))
