import copy
import importlib.util
from pathlib import Path
import numpy as np
import pytest
from embryo import junction_local_challenge as d
from embryo import junction_ternary_stable as stable
from embryo import moving_ternary_stable as moving


def runner():
    path=Path(__file__).resolve().parents[1]/'archive/study-runs/2026-11-08-junction-local-challenge/run.py'
    spec=importlib.util.spec_from_file_location('local_challenge_runner',path)
    w=importlib.util.module_from_spec(spec);spec.loader.exec_module(w)
    return w


def test_energy_components_have_correct_directional_derivatives():
    rng=np.random.default_rng(719)
    u=rng.uniform(.1,.7,(4,6,7));u/=u.sum(0)
    direction=rng.normal(size=u.shape);direction-=direction.mean(0)
    sigma=moving.tensions();dx=.02;delta=.03
    energies,forces=d.decompose(u,sigma,dx,delta)
    en,f=stable.energy_force(u,sigma,dx,delta)
    assert abs(sum(energies.values())-en)<1e-12
    assert np.max(abs(sum(forces.values())-f))<1e-10
    eps=1e-7
    plus,_=d.decompose(u+eps*direction,sigma,dx,delta)
    minus,_=d.decompose(u-eps*direction,sigma,dx,delta)
    for term,force in [('potential',forces['potential']),('gradient',forces['gradient_coefficient']+forces['gradient_flux']),('correction',forces['correction'])]:
        assert np.isclose((plus[term]-minus[term])/(2*eps),float(np.sum(force*direction)*dx*dx),rtol=1e-7,atol=1e-8)


def test_local_insertion_preserves_unselected_values_and_inherited_error():
    u=np.zeros((4,5,6));u[0]=.6;u[1]=.3;u[2]=.1+2e-14;original=u.copy();idx=(2,3)
    assert np.array_equal(d.insert(u,idx,0),u)
    v=d.insert(u,idx,1e-7)
    assert np.array_equal(u,original)
    assert v[3,idx[0],idx[1]]==1e-7 and np.count_nonzero(v[3])==1
    mask=np.ones(u.shape[1:],bool);mask[idx]=False
    assert np.array_equal(v[:,mask],u[:,mask])
    assert abs(v[:,idx[0],idx[1]].sum()-1)>1e-14
    for a in [-1,1,np.nan]:
        with pytest.raises(ValueError):d.insert(u,idx,a)
    with pytest.raises(ValueError):d.insert(v,idx,1e-7)


def test_growth_coefficient_matches_small_seed_velocity():
    u=np.zeros((4,6,7));u[0]=.4;u[1]=.35;u[2]=.25;idx=(3,3)
    _,f=stable.energy_force(u,moving.tensions(),.02,.03)
    expected=d.local_growth(u,f,idx)
    v=d.insert(u,idx,1e-9);_,fv=stable.energy_force(v,moving.tensions(),.02,.03)
    actual=moving.baseline.velocity(v,fv,np.zeros(u.shape[1:],bool))[3,3,3]/1e-9
    assert np.isclose(actual,expected,rtol=1e-6)


def test_response_distinguishes_transient_growth_and_final_decay():
    assert d.response_class([1,2,.8])==dict(recorded_growth=True,final='decay')
    assert d.response_class([1,1.001,.999])==dict(recorded_growth=False,final='unresolved')
    assert d.relative_difference([1,2],[1,2.1])>.02


def test_preflight_independent_energy_and_panel_design():
    w=runner();c=w.read(w.CONFIG)
    assert len(w.jobs(c))==len({j['key'] for j in w.jobs(c)})==18
    u=np.zeros((4,6,7));u[:3]=np.array([.4,.35,.25])[:,None,None]
    report=w.diagnose(u,(3,3),.02,c)
    assert report['passed'] and len(report['finite_insertions'])==2


def test_end_to_end_audit_detects_artifact_tampering(tmp_path,monkeypatch):
    w=runner();c=copy.deepcopy(w.read(w.CONFIG));c.update(sources=['toy'],end=.00005,interval=.000025)
    # Real coordinate grid, uniform mixed state, short horizon; exercise serialization and matching.
    dx=.1;x,y=moving.coordinates(dx);fixed=x*x+y*y>=c['radius']**2
    u=np.zeros((4,)+x.shape);u[:3]=np.array([.4,.35,.25])[:,None,None]
    idx=(len(x)//2,len(x)//2)
    monkeypatch.setattr(w,'source',lambda config,name:(u.copy(),fixed.copy(),idx,dx))
    root=tmp_path/'study';root.mkdir();(root/'cases').mkdir()
    w.write(root/'protocol.json',dict(config=c,jobs=w.jobs(c),pins={}))
    for j in w.jobs(c):w.worker(root,j,c)
    review=w.audit(root)
    assert review['complete'] and review['paths']==6 and review['numerical_passed']
    assert len(review['paired_comparisons'])==3 and len(review['amplitude_comparisons'])==2
    victim=root/'cases'/w.jobs(c)[0]['key']/'history.json'
    victim.write_text(victim.read_text()+' ')
    with pytest.raises(ValueError,match='Artifact changed'):w.audit(root)
