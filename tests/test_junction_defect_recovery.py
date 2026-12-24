import copy
import importlib.util
from pathlib import Path
import numpy as np
import pytest
from embryo import junction_defect_recovery as d
from embryo import junction_profile_refinement as profile
from embryo import moving_ternary_stable as model


def runner():
    path=Path(__file__).resolve().parents[1]/'archive/study-runs/2026-11-08-junction-defect-recovery/run.py'
    spec=importlib.util.spec_from_file_location('recovery_runner',path);w=importlib.util.module_from_spec(spec);spec.loader.exec_module(w);return w


def test_taper_preserves_exterior_and_matches_registered_reconstruction():
    rng=np.random.default_rng(13);u=np.zeros((4,100,100));u[:3]=rng.uniform(.01,1,(3,100,100));u[:3]/=u[:3].sum(0)
    index=(39,35);x,y=model.coordinates(.01);origin=[x[index],y[index]]
    smooth,masks,weight=d.prepare(u,index,.01)
    np.testing.assert_allclose(smooth.sum(0),1,atol=1e-14)
    assert smooth.min()>=0 and np.array_equal(smooth[:,weight==0],u[:,weight==0])
    assert np.array_equal(smooth[:,masks['fixed']],u[:,masks['fixed']])
    expected,_=profile.profile(np.array([0.]),.03,u,origin,.01)
    np.testing.assert_allclose(smooth[:,index[0],index[1]],expected[:,0,0],atol=1e-14)
    with pytest.raises(ValueError):d.prepare(u,(3,3),.01)


def test_map_records_singular_regions_without_claiming_resolved_growth():
    u=np.zeros((4,4,4));u[0]=.6;u[1]=.4;f=np.zeros_like(u)
    masks={n:np.ones((4,4),bool) for n in ['core','shell','full']}
    u[:,0,0]=[1,0,0,0]
    result=d.maps(u,f,masks,(2,2))
    assert result['site_growth_resolved']
    for r in result['regions'].values():
        assert not r['growth_resolved'] and r['singular_count']==1 and r['maximum_growth'] is None
    u[3,2,2]=1e-8
    assert not d.maps(u,f,masks,(2,2))['applicable']


def test_recurrence_requires_clear_initial_state_and_two_consecutive_hits():
    def row(t,s,l):return dict(time=t,map=dict(applicable=True,site_slope=s,site_growth=l,site_growth_resolved=l is not None))
    h=[row(0,1,-1),row(.005,-1,1),row(.01,1,-1),row(.015,-1,1),row(.02,-1,1)]
    r=d.recurrence(h);assert r['recurred'] and r['first_time']==.015 and r['confirmation_time']==.02
    assert not d.recurrence(h[:3])['recurred']
    initial_bad=copy.deepcopy(h);initial_bad[0]=row(0,-1,1)
    assert not d.recurrence(initial_bad)['initially_cleared'] and not d.recurrence(initial_bad)['recurred']
    h[-1]=row(.02,-1,None);assert not d.recurrence(h)['recurred']


def test_full_workflow_and_tamper_detection(tmp_path,monkeypatch):
    w=runner();c=copy.deepcopy(w.read(w.CONFIG));assert len(w.jobs(c))==24
    c.update(sources=['toy'],end=.00005,interval=.000025)
    dx=.1;x,y=model.coordinates(dx);u=np.zeros((4,*x.shape));u[:3]=np.array([.4,.35,.25])[:,None,None]
    index=(5,5);fixed=x*x+y*y>=c['radius']**2
    masks=dict(fixed=fixed,core=~fixed,shell=~fixed,full=~fixed)
    monkeypatch.setattr(w,'source',lambda c,j:(u.copy(),masks,index,dx))
    root=tmp_path/'study';root.mkdir();(root/'cases').mkdir()
    w.write(root/'protocol.json',dict(config=c,jobs=w.jobs(c),pins={}))
    for j in w.jobs(c):w.worker(root,j,c)
    report=w.audit(root)
    assert report['paths']==12 and report['numerical_passed']
    assert len(report['recurrences'])==2 and all(not x['recurrence_supported'] for x in report['recurrences'])
    path=root/'cases'/w.jobs(c)[0]['key']/'history.json';path.write_text(path.read_text()+' ')
    with pytest.raises(ValueError,match='Changed artifact'):w.audit(root)
