import numpy as np
from benchmarks.rim_moving_balanced_cap import fixture
from embryo.deformable_loaded_contact import load_shape
from embryo.deformable_gap_contact import SharedShapeGap
from embryo.rim_consistent_metric import ConsistentMetricDoublet


def setup_gap():
    x,cells,patch=fixture(12,4)
    model=ConsistentMetricDoublet(x,cells,patch,friction_length=.2,minimum_triangle_quality=.15)
    return x, SharedShapeGap(model,load_shape(cells,len(x)))


def test_cohesive_gradient_includes_area_change():
    x,model=setup_gap();rng=np.random.default_rng(12)
    dx=rng.normal(size=x.shape);dg=.3;g=.03;h=1e-6
    E,G=model.energy_gradient(x,g)
    plus=model.energy_gradient(x+h*dx,g+h*dg)[0]
    minus=model.energy_gradient(x-h*dx,g-h*dg)[0]
    np.testing.assert_allclose((plus-minus)/(2*h),G@np.r_[dx.ravel(),dg],rtol=1e-7,atol=1e-7)
    np.testing.assert_allclose(model.energy_gradient(x,0)[0],model.model.energy_gradient(x)[0],atol=1e-14)


def test_metric_pullback_matches_independent_shell_quadrature():
    x,model=setup_gap();rng=np.random.default_rng(83)
    y=rng.normal(size=3*len(x)+1);v=y[:-1].reshape(-1,3);w=y[-1]
    expected=0.
    for k,faces in enumerate(model.model.cell_faces):
        s=.5 if k==0 else -.5; u=v+np.array([0,0,s*w])
        p=x[faces];area=np.linalg.norm(np.cross(p[:,1]-p[:,0],p[:,2]-p[:,0]),axis=1)/2
        f=u[faces]; expected+=np.sum(area*(np.sum(f*f,axis=(1,2))+np.sum(f.sum(axis=1)**2,axis=1))/12)
        e=model.rim_edges;length=np.linalg.norm(x[e[:,1]]-x[e[:,0]],axis=1);ve=u[e]
        expected+=.2*np.sum(length*(np.sum(ve*ve,axis=(1,2))+np.sum(ve.sum(axis=1)**2,axis=1))/6)
    M=model.metric(x)
    np.testing.assert_allclose(y@M@y,expected,rtol=1e-13,atol=1e-13)
    assert np.linalg.eigvalsh(M.toarray()).min()>0
    assert np.max(abs(M[:-1,-1].toarray()))>0


def test_bond_and_open_kkt_and_zero_gap_shell_map():
    x,model=setup_gap();closed=model.solve(x,0,0,True);opened=model.solve(x,.01,0,False)
    assert closed['reaction']>0 and abs(closed['velocity'][-1])<1e-11
    for result in (closed,opened):
        assert result['kkt']<1e-11 and result['constraint']<1e-11
        assert result['dissipation']>0
    assert opened['reaction']==0
    xx,cells=model.open_geometry(x,0)
    from embryo.vertex_doublet import signed_volume_gradient
    np.testing.assert_allclose([signed_volume_gradient(xx,c)[0] for c in cells],closed['volumes'],atol=1e-13)


def test_static_report_serializes_nested_numpy_scalars():
    import json
    from benchmarks.deformable_shared_gap_static import clean
    record={'gates':{'pass':np.bool_(True)},'metrics':[np.float64(.25),np.int64(3)],'nested':(np.bool_(False),)}
    assert json.loads(json.dumps(clean(record),allow_nan=False)) == {
        'gates':{'pass':True},'metrics':[.25,3],'nested':[False]}


def test_phase_exchange_and_force_controls():
    from benchmarks.deformable_shared_gap_moving import advance_chem, force, H, INC
    assert np.allclose([force(s*H,True) for s in (0,.25,.75,1)],[0,32,-32,0])
    assert force(H/4,False)==0
    volumes=np.array([2.,3.,4.]);initial=np.array([1.,.2,.3])*volumes
    amounts=np.column_stack([initial,initial,.4*volumes]);flux=np.zeros((3,3))
    bonded,bflux=advance_chem(amounts,flux,volumes,.1,0)
    opened,oflux=advance_chem(bonded,bflux,volumes,.1,1)
    np.testing.assert_allclose(opened.sum(axis=0),amounts.sum(axis=0),atol=1e-14)
    np.testing.assert_allclose(opened-amounts,INC@oflux,atol=1e-14)
    np.testing.assert_allclose(oflux[0],bflux[0],atol=1e-15)
    np.testing.assert_allclose(oflux[1:,1],0,atol=1e-15)
    np.testing.assert_allclose(opened[:,2]/volumes,.4,atol=1e-15)
