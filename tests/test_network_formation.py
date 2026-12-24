"""Manufactured mechanics-free circuit/graph fixtures, not empirical scoring."""
import copy
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from embryo.network_formation import (MeanLigandCircuit, cell_fields, contrast, initial,
    jobs, make_model, mode_matrix, profile, read, ring, PROTOCOL)
from embryo.tristable import EndogenousPairCircuit


@pytest.fixture
def cfg():
    return read(PROTOCOL)


def complex_jacobian(fun,y):
    cols=[]
    for i in range(len(y)):
        z=y.astype(complex);z[i]+=1e-30j
        cols.append(np.imag(fun(z))/1e-30)
    return np.stack(cols,axis=1)


def independent_cell(y,F,p):
    G,N,R,E=y
    h=lambda x,k,r:x**r/(k**r+x**r)
    return np.array([
        (p['vsg1']*h(E,p['Kag1'],p['r'])+p['vsg2']*h(G,p['Kag2'],p['s']))/(1+(N/p['Kig'])**p['q'])-p['kdg']*G,
        (p['vsn1']/(1+(E/p['Kin1'])**p['u'])+p['vsn2']*h(N,p['Kan'],p['v']))/(1+(G/p['Kin2'])**p['w'])-p['kdn']*N,
        p['vsfr1']/(1+N/p['Kifr'])+p['vsfr2']*h(G,p['Kafr'],1)-p['kdfr']*R,
        p['va']*R*F/(p['Kd']+F)*(1-E)/(p['Ka']+1-E)-p['vin']*E/(p['Ki']+E)])


def test_shared_dynamic_pool_matches_independent_equations_and_source_pair(cfg):
    model=make_model(cfg,'well_mixed',2)
    y=np.array([.4,.8,2.2,.25,.5,.7,2.3,.28,.07])
    p=cfg['ligand_parameters'];N=y[[1,5]]
    secretion=p['basal']+p['vsf']*N**p['z']/(p['Kaf']**p['z']+N**p['z'])
    expected=np.r_[independent_cell(y[:4],y[-1],cfg['parameters']),
        independent_cell(y[4:8],y[-1],cfg['parameters']),secretion.mean()-p['kdf']*y[-1]]
    assert np.allclose(model.rhs(0,y),expected,rtol=2e-15,atol=2e-15)
    pair=EndogenousPairCircuit(cfg['parameters'],p,0.)
    assert np.allclose(model.rhs(0,y),pair.rhs(y),rtol=2e-15,atol=2e-15)


def test_shared_pool_jacobian_and_total_amount_budget(cfg):
    model=make_model(cfg,'well_mixed',2)
    y=np.array([.4,.8,2.2,.25,.5,.7,2.3,.28,.07,.1,.02])
    assert np.allclose(model.augmented_jacobian(0,y),complex_jacobian(lambda z:model.augmented_rhs(0,z),y),rtol=3e-12,atol=3e-12)
    d=model.augmented_rhs(0,y)
    assert 2*d[8] == pytest.approx(d[-2]-d[-1],abs=1e-16)


def test_ring_has_declared_discrete_spectrum_and_conserves_exchange(cfg):
    g=ring(16,cfg['edge_conductance']);K=np.diag(g.sum(1))-g
    assert np.array_equal(g,g.T) and np.all(np.diag(g)==0)
    assert np.allclose(g.sum(1),2*cfg['edge_conductance'])
    expected=2*cfg['edge_conductance']*(1-np.cos(2*np.pi*np.arange(16)/16))
    assert np.allclose(np.linalg.eigvalsh(K),sorted(expected),atol=1e-15)
    assert np.max(abs(K.sum(0)))<1e-15


@pytest.mark.parametrize('m',[0,1,4,8])
def test_mode_block_is_exact_projection_of_full_local_jacobian(cfg,m):
    n=16;reference=make_model(cfg,'well_mixed',1);local=make_model(cfg,'local')
    x=np.array([.4,.8,2.2,.25,.07]);v=np.cos(2*np.pi*m*np.arange(n)/n)
    z=np.array([.3,-.1,.2,.4,.5]);lam=2*cfg['edge_conductance']*(1-np.cos(2*np.pi*m/n))
    y=np.r_[np.tile(x[:4],n),np.repeat(x[4],n)]
    lift=lambda a:np.r_[(v[:,None]*a[:4]).ravel(),v*a[4]]
    expected=lift(mode_matrix(reference,x,'local',lam,normalized=False)@z)
    actual=local.jacobian(0,y,ring(n,cfg['edge_conductance']))@lift(z)
    assert np.allclose(actual,expected,rtol=1e-12,atol=1e-12)


def test_well_mixed_transverse_block_has_no_ligand_perturbation(cfg):
    reference=make_model(cfg,'well_mixed',1);model=make_model(cfg,'well_mixed',16)
    x=np.array([.4,.8,2.2,.25,.07]);v=profile('alternating_plus',16);z=np.array([.3,-.1,.2,.4])
    y=np.r_[np.tile(x[:4],16),x[4]]
    perturb=np.r_[(v[:,None]*z).ravel(),0.]
    expected=np.r_[(v[:,None]*(mode_matrix(reference,x,'transverse',normalized=False)@z)).ravel(),0.]
    assert np.allclose(model.jacobian(0,y)@perturb,expected,atol=1e-12)


@pytest.mark.parametrize('name',['low','alternating','broad'])
def test_transient_seeds_are_positive_balanced_and_only_change_initial_receptors(cfg,name):
    n=cfg['cells'];v=profile(name+'_plus',n)
    assert abs(v.mean())<1e-15 and max(abs(v))==pytest.approx(1.)
    assert np.array_equal(v,-profile(name+'_minus',n))
    for context in ('local','well_mixed'):
        y=initial(cfg,context,name+'_plus');base=initial(cfg,context,'uniform')
        changed=np.flatnonzero(y!=base)
        assert set(changed) <= set(np.arange(n)*4+2)
        assert np.all(y[np.arange(n)*4+2]>0)
        assert y[4*n:-2].sum()*(1 if context=='local' else n)==pytest.approx(n*cfg['initial_ligand_concentration'])


def test_low_and_alternating_signs_are_rotations_broad_signs_are_not():
    assert np.array_equal(np.roll(profile('low_plus',16),8),profile('low_minus',16))
    assert np.array_equal(np.roll(profile('alternating_plus',16),1),profile('alternating_minus',16))
    assert not any(np.array_equal(np.roll(profile('broad_plus',16),i),profile('broad_minus',16)) for i in range(16))
    coefficients=np.fft.fft(profile('broad_plus',16))
    assert abs(coefficients[0])<1e-14 and np.all(abs(coefficients[1:])>1.)


def test_same_uniform_trajectory_and_ligand_budget_in_short_manufactured_run(cfg):
    n=4;cfg=copy.deepcopy(cfg);cfg['cells']=n
    results=[]
    for context in ('local','well_mixed'):
        model=make_model(cfg,context);g=ring(n,cfg['edge_conductance']);y=initial(cfg,context,'uniform')
        f=(lambda t,z:model.augmented_rhs(t,z,g)) if context=='local' else model.augmented_rhs
        sol=solve_ivp(f,[0,.05],y,method='Radau',rtol=1e-10,atol=1e-12)
        assert sol.success
        fields=cell_fields(sol.y[:,-1],context,n)
        assert np.max(np.ptp(fields,axis=0))<1e-12
        amount=sol.y[4*n:4*n+n,-1].sum() if context=='local' else n*sol.y[4*n,-1]
        assert abs(amount-n*cfg['initial_ligand_concentration']-sol.y[-2,-1]+sol.y[-1,-1])<1e-12
        results.append(fields)
    assert np.allclose(results[0],results[1],rtol=1e-10,atol=1e-12)


def test_declared_contrast_requires_both_genes_and_opposing_profiles(cfg):
    n=cfg['cells'];reference=make_model(cfg,'well_mixed',1);scales=reference.upper_bounds
    times=np.array([0.,80.,90.,100.]);field=np.tile([.2,.8,2.,.2],(4,n,1))
    v=np.linspace(-1,1,n)
    field[:,:,0]+=.1*v;field[:,:,1]-=.1*v
    y=np.concatenate((field.reshape(4,-1),np.full((4,1),.066),np.zeros((4,2))),axis=1)
    assert contrast(y,'well_mixed',cfg,scales,times)['sustained_opposing_contrast']
    y2=y.copy();y2[:,np.arange(n)*4+1]=.8+.1*v
    assert not contrast(y2,'well_mixed',cfg,scales,times)['sustained_opposing_contrast']
    y3=y.copy();y3[-1,np.arange(n)*4]=.2
    assert not contrast(y3,'well_mixed',cfg,scales,times)['sustained_opposing_contrast']


def test_fixed_budget_has_no_bias_noise_fits_or_development(cfg):
    tasks=jobs(cfg)
    assert len(tasks)==100
    assert sum(t['kind']=='uniform' for t in tasks)==4
    assert sum(t['kind']=='variational' for t in tasks)==40
    assert sum(t['kind']=='nonlinear' for t in tasks)==56
    assert not cfg['maintained_cell_specific_bias'] and not cfg['continuous_noise']
    assert cfg['execution']['fits']==0 and cfg['execution']['new_developmental_histories']==0


@pytest.mark.parametrize('name',['bad','low_unknown'])
def test_invalid_profiles_fail(name):
    with pytest.raises(ValueError,match='Unknown initial'):
        profile(name,16)
