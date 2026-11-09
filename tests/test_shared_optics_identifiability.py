from copy import deepcopy
from pathlib import Path
import json,sys
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'benchmarks/stage_response'))
from shared_optics_identifiability import (truth_state,integrate,encode,decode,JointPrehistory,fit_group,forecast_model)
CFG=json.loads((Path(__file__).resolve().parents[1]/'benchmarks/stage_response/shared_optics_identifiability_config.json').read_text())


def problem(n=2,optics='shared',schedule='hourly_aligned',diversity='heterogeneous'):
    state=truth_state(CFG,n,diversity);t=CFG['schedules'][schedule]
    _,y=integrate(state,CFG['clock'],CFG['gain'],CFG['background'],t,CFG)
    p=JointPrehistory(t,y,np.median(y,axis=0),optics,CFG)
    z=encode(state,CFG['clock'],CFG['gain'],CFG['background'],optics,p.scale)
    return p,z


@pytest.mark.parametrize('optics',['shared','unshared'])
def test_analytic_joint_sensitivity_matches_finite_difference(optics):
    p,z=problem(optics=optics);J=p.jac(z).copy()
    for j in range(len(z)):
        step=np.zeros_like(z);step[j]=1e-5
        derivative=(p.fun(z+step)-p.fun(z-step))/(2e-5)
        np.testing.assert_allclose(J[:,j],derivative,rtol=5e-5,atol=4e-7)


@pytest.mark.parametrize('n,optics,count',[(4,'shared',17),(4,'unshared',29),(8,'shared',29),(8,'unshared',57)])
def test_unknown_counts_and_exact_oracle(n,optics,count):
    p,z=problem(n,optics)
    assert len(z)==count and np.max(abs(p.fun(z)))<1e-8


def test_physical_embedding_preserves_shared_signal_and_clock():
    p,z=problem();state,k,gain,bg=decode(z,p.n,'shared',p.scale)
    u=JointPrehistory(p.times,p.observed,p.baseline,'unshared',CFG)
    expanded=encode(state,k,gain,bg,'unshared',u.scale)
    np.testing.assert_allclose(p.fun(z),u.fun(expanded),atol=1e-12)
    assert decode(expanded,u.n,'unshared',u.scale)[1]==k


@pytest.mark.parametrize('schedule,rank',[('hourly_offset',13),('hourly_aligned',15)])
def test_repeated_trajectory_rank_law(schedule,rank):
    p,z=problem(4,'shared',schedule,'repeated');s=np.linalg.svd(p.jac(z),compute_uv=False)
    assert np.count_nonzero(s>s[0]*1e-8)==rank


def test_sharing_is_an_equality_constraint():
    p,z=problem();state,k,gain,bg=decode(z,p.n,'shared',p.scale)
    gain[1,0]*=1.1
    with pytest.raises(ValueError):encode(state,k,gain,bg,'shared',p.scale)
    assert len(encode(state,k,gain,bg,'unshared',p.scale))==15


def test_future_values_cannot_change_prehistory_fit_and_embedding():
    c=deepcopy(CFG);c['multistarts']=0;c['probe_directions']=0
    a=fit_group((c,0,4,'heterogeneous','hourly_offset'));c['forecast_hours']=[20,30]
    assert fit_group((c,0,4,'heterogeneous','hourly_offset'))==a
    assert a[1]['shared_embedding_map']=={'oracle':'oracle'}
    prediction=forecast_model(a[0],CFG,'frozen')
    assert prediction['fit_sha256']=='frozen' and not prediction['tubes']['exact']['ambiguous']


def test_invalid_prehistory_rejected():
    p,_=problem()
    with pytest.raises(ValueError):JointPrehistory([-1,1],np.ones((2,2,2)),np.ones((2,2)),'shared',CFG)
    with pytest.raises(ValueError):JointPrehistory(p.times,p.observed,np.full((2,2),np.nan),'shared',CFG)
