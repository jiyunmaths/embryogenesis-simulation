"""Manufactured conservative-cleavage fixtures, not scientific source outcomes."""
import copy

import numpy as np
import pytest

from embryo.graph_cleavage import (PROTOCOL, family_fields, fields, model, outcome,
    plan, prepare, solve_job, spectrum)
from embryo.network_formation import case, read
from test_network_formation import complex_jacobian, independent_cell


@pytest.fixture
def cfg():
    c=copy.deepcopy(read(PROTOCOL));c['cells']=4;return c


def source(n):
    cells=np.array([[.4+.04*i,.8-.03*i,2.2+.02*i,.25+.01*i] for i in range(n)])
    F=np.linspace(.06,.08,n);amount=F.sum()
    return np.r_[cells.ravel(),F,.5,.5-(amount-n*.066)]


@pytest.mark.parametrize('arm',['undivided','lifted','ring_inherit','ring_erased'])
def test_capacity_amount_activity_totals_and_budgets_are_preserved(cfg,arm):
    N=cfg['cells'];s=source(N);p=prepare(s,cfg,arm);c=p['capacities'];n=len(c);y=p['state'];f=fields(y,c)
    assert c.sum()==N and y[4*n:5*n].sum()==pytest.approx(s[4*N:5*N].sum(),abs=1e-16)
    assert np.array_equal(y[-2:],s[-2:])
    assert np.allclose((f[:,:4]*c[:,None]).sum(0),s[:4*N].reshape(N,4).sum(0),atol=1e-15)
    assert np.array_equal(f[:,4],s[4*N:5*N] if arm=='undivided' else np.repeat(s[4*N:5*N],2))
    if arm=='ring_erased':assert np.max(np.ptp(f[:,:4],axis=0))==0.
    else:assert np.array_equal(f[:,:4],s[:4*N].reshape(N,4) if arm=='undivided' else np.repeat(s[:4*N].reshape(N,4),2,axis=0))


@pytest.mark.parametrize('arm',['undivided','lifted','ring_inherit','ring_erased'])
def test_all_capacity_scaled_rhs_and_jacobians_match_independent_equations(cfg,arm):
    p=prepare(source(cfg['cells']),cfg,arm);m=model(cfg,p);y=p['state'];c=p['capacities'];g=p['conductances'];n=len(c)
    d=m.augmented_rhs(100.,y,g)
    assert np.allclose(m.augmented_jacobian(100.,y,g),complex_jacobian(lambda z:m.augmented_rhs(100.,z,g),y),rtol=3e-12,atol=3e-12)
    f=fields(y,c);lp=cfg['ligand_parameters'];N=f[:,1];F=f[:,4]
    production=c*(lp['basal']+lp['vsf']*N**lp['z']/(lp['Kaf']**lp['z']+N**lp['z']))
    K=np.diag(g.sum(1))-g
    assert np.allclose(d[4*n:5*n],production-lp['kdf']*y[4*n:5*n]-K@F,atol=2e-17)
    assert d[4*n:5*n].sum()==pytest.approx(d[-2]-d[-1],abs=2e-17)
    for i in range(n):assert np.allclose(d[4*i:4*i+4],independent_cell(f[i,:4],F[i],cfg['parameters']),atol=2e-15)


def test_exact_lift_rhs_and_full_jacobian_commute_with_parent_mapping(cfg):
    n=cfg['cells'];s=source(n);a=prepare(s,cfg,'undivided');b=prepare(s,cfg,'lifted')
    ma,mb=model(cfg,a),model(cfg,b)
    lift=lambda y:prepare(y,cfg,'lifted')['state']
    da=ma.augmented_rhs(100.,a['state'],a['conductances']);db=mb.augmented_rhs(100.,b['state'],b['conductances'])
    assert np.allclose(db,lift(da),atol=2e-15,rtol=2e-15)
    v=np.linspace(-.3,.4,len(s));Ja=ma.augmented_jacobian(100.,s,a['conductances']);Jb=mb.augmented_jacobian(100.,b['state'],b['conductances'])
    assert np.allclose(Jb@lift(v),lift(Ja@v),atol=2e-15,rtol=2e-15)
    assert np.allclose(family_fields(fields(b['state'],b['capacities']),b['capacities'],b['family']),fields(s,np.ones(n)),atol=0)


def test_refined_ring_has_fixed_domain_diffusivity_but_changes_near_nyquist_motif(cfg):
    cfg=copy.deepcopy(cfg);cfg['cells']=16;s=source(16);g=cfg['edge_conductance']
    spectra={arm:spectrum(prepare(s,cfg,arm),16) for arm in cfg['arms']}
    for arm in cfg['arms']:
        a=spectra[arm];assert min(a['eigenvalues'])>-1e-14 and a['motif_residual']<1e-14
        assert a['inherited_motif_eigenvalue']==pytest.approx(g*(4 if arm in ('undivided','lifted') else 8),abs=1e-15)
    expected16=sorted(2*g*(1-np.cos(2*np.pi*np.arange(16)/16)))
    expected32=sorted(8*g*(1-np.cos(2*np.pi*np.arange(32)/32)))
    assert np.allclose(spectra['undivided']['eigenvalues'],expected16,atol=2e-15)
    assert np.allclose(spectra['ring_inherit']['eigenvalues'],expected32,atol=2e-15)
    # Low fixed-domain modes agree increasingly with continuum scaling; the
    # inherited near-Nyquist motif instead changes by a factor of two.
    assert 1.<expected32[1]/expected16[1]<1.02


def test_division_and_erasure_do_not_inject_uniform_signal_asymmetry(cfg):
    s=source(cfg['cells']);s[:4*cfg['cells']]=np.tile([.4,.8,2.2,.25],cfg['cells']);s[4*cfg['cells']:-2]=.07
    for arm in cfg['arms']:
        p=prepare(s,cfg,arm);m=model(cfg,p);d=m.augmented_rhs(100.,p['state'],p['conductances']);n=len(p['capacities'])
        assert np.max(np.ptp(d[:4*n].reshape(n,4),axis=0))==0.
        assert np.ptp(d[4*n:5*n]/p['capacities'])<1e-16


@pytest.mark.parametrize('arm,mode,expected',[('ring_inherit',1,'retained'),('ring_inherit',-1,'donor_reversed'),
    ('ring_inherit',0,'lost'),('ring_erased',1,'reconstructed_donor_aligned'),
    ('ring_erased',-1,'reconstructed_donor_reversed'),('ring_erased',0,'no_resolved_reconstruction')])
def test_context_reconstruction_is_never_mislabelled_retention(cfg,arm,mode,expected):
    n=cfg['cells'];s=source(n);v=(-1.)**np.arange(n)
    cells=s[:4*n].reshape(n,4);cells[:,0]=.4+.1*v;cells[:,1]=.8-.1*v
    p=prepare(s,cfg,arm);y=np.tile(p['state'],(3,1));nn=len(p['capacities'])
    for k in (1,2):
        x=y[k,:4*nn].reshape(nn,4);x[:,0]=.4+.1*mode*np.repeat(v,2);x[:,1]=.8-.1*mode*np.repeat(v,2)
    d=dict(state=y,times=np.array([100.,170.,190.]),capacities=p['capacities'],family=p['family'],source_initial=s)
    assert outcome(d,dict(arm=arm),cfg,model(cfg,p).cell.upper_bounds)['classification']==expected


def test_bounded_design_has_four_arms_and_no_extra_divisions():
    cfg=read(PROTOCOL);assert len(plan(cfg))==32
    assert cfg['daughter_fraction']==.5 and cfg['parent_capacity']==1.
    assert cfg['start_time']==100. and cfg['duration']==190. and cfg['samples']==361
    assert cfg['execution']['new_prefix_integrations']==cfg['execution']['root_calls']==cfg['execution']['fits']==0


def test_short_saved_daughter_continuation_has_exact_initial_mapping(cfg,tmp_path):
    cfg=copy.deepcopy(cfg);cfg.update(duration=100.02,max_step=.005,samples=5)
    parent=tmp_path/'parent';(parent/'cases').mkdir(parents=True);cfg['parent_root']=str(parent)
    out=tmp_path/'new';(out/'cases').mkdir(parents=True)
    task=next(t for t in plan(cfg) if t['arm']=='ring_inherit' and t['variant']=='Radau_tighter')
    s=source(cfg['cells']);np.savez_compressed(parent/'cases'/f"{task['parent']}.npz",times=[100.],state=[s],internal_state=[s])
    solve_job(task,cfg,out);d=case(out,task['key']);p=prepare(s,cfg,task['arm'])
    assert np.array_equal(d['initial'],p['state']) and np.array_equal(d['state'][0],p['state'])
    assert np.array_equal(d['internal_state'][0],p['state']) and np.array_equal(d['source_initial'],s)
    assert d['internal_times'][0]==100. and d['internal_times'][-1]==100.02
    assert (d['state'][-1,-2:]>s[-2:]).all()


def test_rejects_bad_state_arm_or_unequal_cleavage(cfg):
    with pytest.raises(ValueError):prepare(np.zeros(3),cfg,'lifted')
    with pytest.raises(ValueError):prepare(source(cfg['cells']),cfg,'unknown')
    cfg['daughter_fraction']=.4
    with pytest.raises(ValueError):prepare(source(cfg['cells']),cfg,'lifted')
