"""Manufactured matched-stream and conservation checks; no production results."""
import copy
import json
from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose

from embryo.communication_formation import CONTEXTS,P_NAMES,L_NAMES,_rates,simulate,validate
from embryo.fresh_identity_formation import simulate as parent_simulate
from embryo.noise_formation import cell_terms,ligand_production


ROOT=Path(__file__).parents[1]


def fixture():
    p=json.loads((ROOT/'docs/fresh_identity_protocol.json').read_text())
    cfg=dict(p['formation'],parameters=copy.deepcopy(p['parameters']),
        ligand_parameters=copy.deepcopy(p['ligand_parameters']),initial_cell=p['initial_cell'],
        common_signal=p['common_signal'],contexts=CONTEXTS.copy(),edge_conductance=.0825)
    cfg.update(cells=6,populations=2,fine_step=.0001,duration=.04,noise_stop=.02,
        sample_interval=.001,readout_times=[.02,.03,.04],readout_window=.002)
    batch=dict(ids=[0,1],noise_seed=20261114101,bridge_seed=20261114201)
    return cfg,batch


def test_compiled_scalar_rates_match_independent_existing_vector_formulas():
    cfg,batch=fixture();p=cfg['parameters'];l=cfg['ligand_parameters']
    pp=np.array([p[name] for name in P_NAMES]);ll=np.array([l[name] for name in L_NAMES])
    for x in [[.8,1.1,2.,.25],[0.,0.,0.,0.],[3.,2.,6.,1.]]:
        for S in [.001,cfg['common_signal'],.2]:
            a,b,e,q=_rates(np.array(x),S,pp,ll)
            pg,dg,pn,dn,pr,dr,de=cell_terms(p,*np.array(x),S)
            assert_allclose(a,[pg,pn,pr],atol=2e-15,rtol=0)
            assert_allclose(b,[dg,dn,dr],atol=0,rtol=0)
            assert_allclose(e,de,atol=2e-15,rtol=0)
            assert_allclose(q,ligand_production(l,x[1]),atol=1e-18,rtol=0)


def test_shared_anchor_replays_all_parent_samples_and_raw_brownian_draws():
    cfg,batch=fixture();actual=simulate(cfg,batch,'shared');expected=parent_simulate(cfg,batch)
    for name in ['state','ligand','block_GN','window_GN','old_state','old_ligand','integral_GN','production','degradation']:
        assert_allclose(actual[name],expected[name],atol=2e-13,rtol=0,err_msg=name)
    for name in ['last_xi','last_bridge','last_noise_on','steps','dt','times','initial_total']:
        assert np.array_equal(actual[name],expected[name]),name
    for name in ['hits','upper_hits']:
        assert np.array_equal(actual[name],expected[name]),name
    assert actual['max_gene_budget'].max()<1e-12
    assert actual['max_cell_ligand_budget'].max()<1e-12


@pytest.mark.parametrize('context',CONTEXTS)
def test_every_saved_update_reconstructs_context_law_noise_and_projection(context):
    cfg,batch=fixture();data=simulate(cfg,batch,context);l=cfg['ligand_parameters']
    for ri,dt in enumerate(data['dt']):
        for j in range(1,len(data['times'])):
            x=data['sample_old_state'][ri,j];F=data['sample_old_ligand'][ri,j]
            S=cfg['common_signal'] if context=='common' else F
            pg,dg,pn,dn,pr,dr,de=cell_terms(cfg['parameters'],*np.moveaxis(x,-1,0),S)
            new=np.empty_like(x)
            for k,(P,D) in enumerate([(pg,dg),(pn,dn),(pr,dr)]):
                new[...,k]=x[...,k]+dt*(P-D)
                if data['sample_noise_on'][ri,j]:
                    new[0,...,k]+=np.sqrt(dt*(P[0]+D[0])*(1/cfg['omega']))*data['sample_last_xi'][ri,j,...,k]
            new[...,3]=x[...,3]+dt*de
            np.maximum(new,0.,out=new);np.minimum(new[...,3],1.,out=new[...,3])
            q=ligand_production(l,x[...,1]);flow=np.zeros_like(F)
            if context=='local':flow=cfg['edge_conductance']*(np.roll(F,1,-1)+np.roll(F,-1,-1)-2*F)
            if context=='shared':rate=q.mean(-1,keepdims=True)-l['kdf']*F
            else:rate=q-l['kdf']*F+flow
            assert_allclose(new,data['state'][ri,j],atol=3e-15,rtol=0)
            assert_allclose(F+dt*rate,data['ligand'][ri,j],atol=1e-16,rtol=0)
    x=data['state'];P=data['gene_production'];D=data['gene_degradation']
    residual=x[...,:3]-np.array(cfg['initial_cell'])[:3]-P+D-data['gene_noise']-data['gene_projection'][...,:3]
    assert abs(residual).max()<1e-13
    residual=data['ligand']-cfg['initial_ligand']-data['cell_ligand_production']+data['cell_ligand_degradation']-data['cell_transport']
    assert abs(residual).max()<1e-14
    assert abs(data['cell_transport'].sum(-1)).max()<1e-14
    assert np.array_equal(data['state'][:,:,1],np.broadcast_to(data['state'][:,:,1,:1,:1],data['state'][:,:,1].shape))
    assert data['max_noiseoff_root_motion'].max()<1e-12
    assert not data['sample_noise_on'][:,21:].any()
    assert not data['sample_last_xi'][:,21:].any()
    assert not data['sample_last_bridge'][21:].any()
    if context in ['common','autocrine']:assert not data['cell_transport'].any()


def test_contexts_share_every_raw_draw_but_shadow_ligand_is_unperceived():
    cfg,batch=fixture();common=simulate(cfg,batch,'common');changed=copy.deepcopy(cfg)
    changed['ligand_parameters']['vsf']*=2
    second=simulate(changed,batch,'common')
    assert np.array_equal(common['state'],second['state'])
    assert not np.array_equal(common['ligand'],second['ligand'])
    for context in ['shared','local','autocrine']:
        other=simulate(cfg,batch,context)
        assert np.array_equal(common['sample_last_xi'],other['sample_last_xi'])
        assert np.array_equal(common['sample_last_bridge'],other['sample_last_bridge'])


def test_invalid_context_clock_and_batch_rejected():
    cfg,batch=fixture()
    with pytest.raises(ValueError):simulate(cfg,batch,'clamped')
    with pytest.raises(ValueError):simulate(cfg,dict(batch,ids=[0,0]),'common')
    bad=copy.deepcopy(cfg);bad['contexts'].reverse()
    with pytest.raises(ValueError):validate(bad)
    bad=copy.deepcopy(cfg);bad['sample_interval']=.0001
    with pytest.raises(ValueError):validate(bad)
