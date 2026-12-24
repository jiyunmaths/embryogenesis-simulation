"""Mesh comparison geometry and final acceptance/report path, without GPU."""
from dataclasses import asdict,replace
import importlib.util
from pathlib import Path
import numpy as np
import pytest
from embryo.surface_contact_screen import Settings

REPO=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('mesh_workflow',REPO/'archive/study-runs/2026-11-08-surface-contact-mesh/run.py')
w=importlib.util.module_from_spec(spec);spec.loader.exec_module(w)


def test_fixed_four_path_panel_and_controls():
    c=w.read(w.CONFIG);panel=w.jobs(c)
    assert len(panel)==len({x['key'] for x in panel})==4
    assert sum(w.steps(c['end'],x['dt']) for x in panel)==192000
    for job in panel:
        s=Settings(**job['settings'])
        assert tuple(map(len,w.model.coordinates(s)))==(120,120,160)
        assert asdict(replace(s,dx=.014))==asdict(Settings(free_gain=2.))
        assert job['key']==job['source_key']


@pytest.mark.parametrize('change',[{'gains':[1.,2.]},{'dx':.007},{'stretches':[1.]},{'clocks':{'coarse':.01,'fine':.005}}])
def test_scope_changes_rejected(change):
    with pytest.raises(ValueError):w.jobs(dict(w.read(w.CONFIG),**change))


def meshes():return Settings(dx=.021,radial_extent=.126,axial_half_extent=.168),Settings(dx=.042,radial_extent=.126,axial_half_extent=.168)


def affine(c):
    x,y,z=np.meshgrid(*w.model.coordinates(c),indexing='ij')
    a=.2+.2*x-.1*y+.1*z;b=.3-.1*x+.1*y
    return np.stack([a,b,1-a-b])


def test_sampling_preserves_affine_fields_and_simplex_on_shared_domain():
    fine,coarse=meshes();result=w.coarse_sample(affine(fine),fine,coarse)
    np.testing.assert_allclose(result,affine(coarse),atol=2e-16,rtol=0)
    np.testing.assert_allclose(result.sum(0),1.,atol=3e-16,rtol=0)


def test_identity_sampling():
    fine,_=meshes();p=affine(fine)
    np.testing.assert_allclose(w.coarse_sample(p,fine,fine),p,atol=3e-16,rtol=0)


def test_sampling_rejects_physical_changes_and_wrong_shapes():
    fine,coarse=meshes();p=affine(fine)
    with pytest.raises(ValueError):w.coarse_sample(p,fine,replace(coarse,epsilon=.03))
    with pytest.raises(ValueError):w.coarse_sample(p[:,:-1],fine,coarse)
    with pytest.raises(ValueError):w.coarse_sample(affine(coarse),coarse,fine)


def test_field_comparison_requires_complete_samples_finite_matching_shapes(tmp_path):
    a=tmp_path/'a.npz';b=tmp_path/'b.npz';keys={'p0001'}
    np.savez(a,p0001=np.ones((3,2,2,2)));np.savez(b,p0001=np.zeros((3,2,2,2)))
    assert w.field_difference(a,b,keys)==1
    assert w.field_difference(a,b,keys,lambda x:x-1)==0
    with pytest.raises(ValueError):w.field_difference(a,b,{'p0001','p0002'})
    np.savez(b,p0001=np.full((3,2,2,2),np.nan))
    with pytest.raises(ValueError):w.field_difference(a,b,keys)


def observation(t):
    return dict(time=t,volume_error=0.,boundary_occupancy=0.,simplex_error=0.,minimum_phase=0.,energy=1.,
        projected_rate=0.,volumes=[1.,1.],separation_over_radius=1.,ellipticity=[0.,0.],
        core_components=[1,1],core_fraction=[.2,.2],core_overlap=0.,
        cap=dict(resolved=True,angle_degrees=138.,angle_spread=0.))


@pytest.mark.parametrize('failure',[None,'mesh_angle','stationarity','endpoint_reference','missing_field'])
def test_complete_assessment_and_failure_gates(tmp_path,monkeypatch,failure):
    c=w.read(w.CONFIG);c.update(end=.6,interval=.3,late_window=.3,source_root=str(tmp_path/'source'))
    panel=w.jobs(c);root=tmp_path/'study';root.mkdir();source=Path(c['source_root'])
    w.write(root/'protocol.json',dict(pins={},config=c,jobs=panel))
    # Algebra fixtures exercise report plumbing; physical sampling is tested above.
    monkeypatch.setattr(w,'coarse_sample',lambda p,*args:p)
    def observe(p,s,t):
        obs=observation(t)
        if failure=='stationarity':obs['projected_rate']=.01
        return obs
    monkeypatch.setattr(w.model,'observe',observe)
    for job in panel:
        folder=root/'cases'/job['key'];folder.mkdir(parents=True)
        old=source/'cases'/job['key'];old.mkdir(parents=True)
        history=[observe(None,None,t) for t in [0.,.3,.6]]
        if job['stretch']>1:history[0]['ellipticity']=[.15,.15]
        w.write(folder/'history.json',history)
        fields={f'p{i:04d}':np.full((3,2,2,2),1/3) for i in [1,2]}
        np.savez(folder/'late_fields.npz',**fields)
        w.write(old/'history.json',history)
        np.savez(old/'late_fields.npz',**fields)
        w.write(folder/'result.json',dict(job=job,complete=True,checks=w.prior.checks(history,c['limits']),
            physical=w.prior.physical(history,c,job['stretch']),endpoint_reference=dict(field_error=.1 if failure=='endpoint_reference' else 0.,restart_error=0.),
            artifacts={n:w.sha(folder/n) for n in ['history.json','late_fields.npz']}))
    first=source/'cases'/panel[0]['key']
    if failure=='mesh_angle':
        h=w.read(first/'history.json');h[1]['cap']['angle_degrees']+=4;w.write(first/'history.json',h,replace=True)
    if failure=='missing_field':
        np.savez(first/'late_fields.npz',p0002=np.full((3,2,2,2),1/3))
        with pytest.raises(ValueError,match='Incomplete late fields'):w.assess(root)
        return
    result=w.assess(root);w.write(tmp_path/'review.json',result)
    assert w.read(tmp_path/'review.json')==result
    assert result['complete'] and result['mesh_qualified']==(failure is None)
    assert len(result['paths'])==4 and len(result['mesh'])==4
    assert len(result['paired'])==len(result['restoration'])==2
    if failure=='mesh_angle':assert not result['mesh_passed'] and result['numerical_passed']
    if failure=='stationarity':assert not result['physical_passed'] and result['numerical_passed']
    if failure=='endpoint_reference':assert not result['numerical_passed']
