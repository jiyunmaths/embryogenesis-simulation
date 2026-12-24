"""Manufactured same-clock source/replay checks, without cohort outcomes."""
import copy

import numpy as np
import pytest
from numpy.testing import assert_allclose

from embryo.formation_history_replay import ROLES,simulate,validate
from embryo.communication_formation import simulate as closed_simulate
from embryo.noise_formation import cell_terms,ligand_production
from tests.test_communication_formation import fixture as original_fixture


def fixture():
    cfg,batch=original_fixture();cfg.update(roles=ROLES.copy(),permutation=[1,0],pair_ids=[0,0],batches=[batch])
    return cfg,batch


def test_donor_reproduces_closed_kernel_and_self_replay_matches_every_step_receipt():
    cfg,batch=fixture();data=simulate(cfg,batch);closed=closed_simulate(cfg,batch,'shared')
    donor=data['donor_closed_shared'];self_=data['self_replay']
    for name in ['state','ligand','block_GN','window_GN','gene_production','gene_degradation','gene_noise',
        'gene_projection','cell_ligand_production','cell_ligand_degradation','cell_transport',
        'integral_GN','sample_old_state','sample_old_ligand','sample_last_xi','sample_last_bridge',
        'sample_noise_on','hits','correction','upper_hits']:
        assert np.array_equal(donor[name],closed[name]),name
        assert np.array_equal(donor[name],self_[name]),name
    assert np.array_equal(donor['sample_old_signal'],donor['sample_old_ligand'])
    assert np.array_equal(self_['sample_old_signal'],donor['sample_old_ligand'])


def test_cross_input_is_exact_prestep_paired_donor_and_not_interpolated_or_own_ligand():
    cfg,batch=fixture();data=simulate(cfg,batch)
    donor=data['donor_closed_shared'];cross=data['cross_replay']
    assert np.array_equal(cross['sample_old_signal'],donor['sample_old_ligand'][:,:,:,::-1])
    assert not np.array_equal(cross['sample_old_signal'][:,1:],cross['sample_old_ligand'][:,1:])
    assert cross['donor_ids'].tolist()==[1,0] and cross['pair_ids'].tolist()==[0,0]
    assert not np.array_equal(cross['state'],donor['state'])
    for name in ['sample_last_xi','sample_last_bridge']:
        assert np.array_equal(cross[name],donor[name])


def test_cross_receptor_update_and_independent_physical_own_ligand_are_reconstructible():
    cfg,batch=fixture();data=simulate(cfg,batch)['cross_replay'];l=cfg['ligand_parameters']
    for ri,dt in enumerate(data['dt']):
        for j in range(1,len(data['times'])):
            x=data['sample_old_state'][ri,j];F=data['sample_old_ligand'][ri,j];S=data['sample_old_signal'][ri,j]
            pg,dg,pn,dn,pr,dr,de=cell_terms(cfg['parameters'],*np.moveaxis(x,-1,0),S)
            new=np.empty_like(x)
            for k,(P,D) in enumerate([(pg,dg),(pn,dn),(pr,dr)]):
                new[...,k]=x[...,k]+dt*(P-D)
                if data['sample_noise_on'][ri,j]:new[0,...,k]+=np.sqrt(dt*(P[0]+D[0])*(1/cfg['omega']))*data['sample_last_xi'][ri,j,...,k]
            new[...,3]=x[...,3]+dt*de
            np.maximum(new,0.,out=new);np.minimum(new[...,3],1.,out=new[...,3])
            assert_allclose(new,data['state'][ri,j],atol=3e-15,rtol=0)
            q=ligand_production(l,x[...,1]);expected=F+dt*(q.mean(-1,keepdims=True)-l['kdf']*F)
            assert_allclose(expected,data['ligand'][ri,j],atol=1e-16,rtol=0)
    residual=data['ligand']-cfg['initial_ligand']-data['cell_ligand_production']+data['cell_ligand_degradation']-data['cell_transport']
    assert abs(residual).max()<1e-14
    assert abs(data['cell_transport'].sum(-1)).max()<1e-14
    assert not data['sample_last_xi'][:,21:].any()
    assert not data['sample_last_bridge'][21:].any()


def test_all_noise_off_preparations_stay_symmetric_without_added_heterogeneity():
    cfg,batch=fixture();data=simulate(cfg,batch)
    for role,values in data.items():
        x=values['state'][:,:,1]
        assert np.array_equal(x,np.broadcast_to(x[:,:,:1,:1],x.shape)),role
        assert values['max_noiseoff_root_motion'].max()<1e-12
        assert not values['hits'][:,1].any()


def test_invalid_pair_maps_broken_batches_and_role_selection_rejected():
    cfg,batch=fixture();bad=copy.deepcopy(cfg);bad['permutation']=[0,1]
    with pytest.raises(ValueError):validate(bad)
    bad=copy.deepcopy(cfg);bad['pair_ids']=[0,1]
    with pytest.raises(ValueError):validate(bad)
    bad=copy.deepcopy(cfg);bad['batches']=[dict(batch,ids=[0]),dict(batch,ids=[1])]
    with pytest.raises(ValueError):validate(bad)
    with pytest.raises(ValueError):simulate(cfg,dict(batch,noise_seed=batch['noise_seed']+1))
