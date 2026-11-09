import importlib.util
from pathlib import Path
import numpy as np
import pytest
from scipy.integrate import solve_ivp

path=Path(__file__).resolve().parents[1]/'benchmarks/stage_response/calibrate.py'
spec=importlib.util.spec_from_file_location('stage_calibrate',path)
c=importlib.util.module_from_spec(spec);spec.loader.exec_module(c)


def config():return c.bench.read(c.CONFIG)


def test_full_ligand_reduction_matches_original_network():
    cfg=config();n=4;N=np.array([.5,2.,4.,9.]);G=np.array([3.,1.,.3,.05]);F=np.array([1.,2.,3.,4.])
    original=c.RegulatoryNetwork(np.full((n,n),1/n),**cfg['parameters'])
    state=np.r_[N,G,F];expect=original.rhs(state)
    actual=c.rhs_fast(np.r_[N,G,F.mean()],1.,10.,.9,.1,.1)
    np.testing.assert_allclose(actual[:2*n],expect[:2*n],rtol=1e-14)
    assert actual[-1]==pytest.approx(expect[2*n:].mean())
    assert actual[-1]!=0 # not a quasisteady substitution


def test_jacobian_and_permutation():
    cfg=config();y=np.array([.5,2.,4.,3.,1.,.3,2.]);rhs,jac=c.reference_equations(.25,cfg,3)
    h=1e-6;eye=np.eye(len(y));fd=np.column_stack([(rhs(0,y+h*e)-rhs(0,y-h*e))/(2*h) for e in eye])
    np.testing.assert_allclose(jac(0,y),fd,rtol=1e-6,atol=1e-8)
    perm=np.array([2,0,1,5,3,4,6]);np.testing.assert_allclose(rhs(0,y[perm]),rhs(0,y)[perm])


def test_exact_zero_signal_and_dynamic_ligand():
    y=np.array([.5,2.,3.,1.,2.]);actual=c.integrate_adaptive(y,1.,0.,config())
    np.testing.assert_allclose(actual[:2],10+(y[:2]-10)*np.exp(-1),rtol=1e-7)
    np.testing.assert_allclose(actual[2:4],y[2:4]*np.exp(-10),rtol=1e-5)
    assert abs(actual[-1]-y[-1])>.1


def test_reference_at_extreme_signal_and_intensity():
    cfg=config();y=np.array([.01,20.,100.,.005,10.,40.,40.])
    for r in [.0001,1.]:
        rhs,jac=c.reference_equations(r,cfg,3)
        solution=solve_ivp(rhs,(0,5),y,method='Radau',jac=jac,rtol=1e-11,atol=1e-13)
        actual=c.integrate_adaptive(y,5.,r,cfg)
        assert np.max(abs(np.log(actual/solution.y[:,-1])))<cfg['limits']['solver_log']


def rows():
    result=[]
    for e in ['a','b']:
        for embryo in [e+'1',e+'2']:
            for label,N,G in [('EPI',5.,2.),('PRE',2.,5.),('DP',5.,5.)]:
                result.append(dict(Experiment=e,Embryo_ID=embryo,Xpoint='sp',
                    **{'Identity.km':label,'CH5.ebLogCor':str(N),'CH4.ebLogCor':str(G)}))
    return result


def test_anchor_fitting_never_uses_excluded_labels_or_intensities():
    cells=rows();a=c.anchors(cells,['a'],config())
    for r in cells:
        if r['Experiment']=='b':r['Identity.km']='bad';r['CH5.ebLogCor']='not a number'
    assert c.anchors(cells,['a'],config())==a


def test_objective_never_reads_excluded_endpoints():
    cells=rows();cfg=config();bridge=c.anchors(cells,['a'],cfg)
    records=[dict(Experiment=e,exposure_hours=1.) for e in ['a','b']]
    groups=c.build_groups(cells,records,['a'],bridge)
    target={'a':dict(initial=.3,Control=.3,PD03_1=.6),'b':None}
    value=c.objective(np.log([.1,.1,1.,1.]),groups,bridge,target,cfg)
    target['b']='THIS IS NOT A VALID TARGET'
    assert c.objective(np.log([.1,.1,1.,1.]),groups,bridge,target,cfg)==value


def test_observation_not_a_fate_lock():
    bridge=dict(N_cut=7.,G_cut=.5)
    early=c.observation(np.array([9.,.01,2.]),bridge,.25)
    later=c.observation(np.array([.1,5.,2.]),bridge,.25)
    assert early>.7 and later<.01
