from copy import deepcopy
from pathlib import Path
import json,sys
import numpy as np
import pytest
from scipy.optimize import least_squares
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'benchmarks/stage_response'))
from synthetic_identifiability import (integrate,truth_theta,PrehistoryProblem,encode,
    decode,physical_bounds,fit_case,forecast_case)
CFG=json.loads((Path(__file__).resolve().parents[1]/'benchmarks/stage_response/synthetic_identifiability_config.json').read_text())


@pytest.mark.parametrize('optics',['known','unknown'])
def test_sensitivities_against_central_differences(optics):
    theta=truth_theta(CFG,'low_ligand');t=np.array([-2,-1,0]);_,y=integrate(theta,t,CFG);B=np.median(y,axis=0)
    problem=PrehistoryProblem(t,y,B,optics,theta,CFG);z=encode(theta,B,optics);J=problem.jac(z).copy()
    for j in range(len(z)):
        step=np.zeros_like(z);step[j]=1e-5
        estimate=(problem.fun(z+step)-problem.fun(z-step))/(2e-5)
        np.testing.assert_allclose(J[:,j],estimate,rtol=3e-5,atol=3e-7)


def test_oracle_has_zero_training_residual():
    theta=truth_theta(CFG,'high_ligand');t=np.array(CFG['schedules']['hourly_offset']);_,y=integrate(theta,t,CFG)
    problem=PrehistoryProblem(t,y,np.median(y,axis=0),'unknown',theta,CFG)
    assert np.max(abs(problem.fun(encode(theta,problem.baseline,'unknown'))))<1e-8


def test_two_time_affine_reconstruction_uses_all_predata():
    truth=truth_theta(CFG,'low_ligand');times=[-1.75,-.75];_,y=integrate(truth,times,CFG)
    alternative=truth.copy();alternative[0]*=1.001;x,_=integrate(alternative,times,CFG)
    for m in range(2):alternative[4+m],alternative[6+m]=np.linalg.solve(np.c_[x[:,m],np.ones(2)],y[:,m])
    assert np.all(alternative[4:]>0)
    _,prediction=integrate(alternative,times,CFG)
    np.testing.assert_allclose(prediction,y,rtol=0,atol=1e-10)


def test_known_optics_recovery_on_richer_exact_prehistory():
    theta=truth_theta(CFG,'low_ligand');times=CFG['schedules']['dense_diagnostic'];_,y=integrate(theta,times,CFG);B=np.median(y,axis=0)
    problem=PrehistoryProblem(times,y,B,'known',theta,CFG);lo,hi=physical_bounds(CFG,y,'known',theta)
    fitted=least_squares(problem.fun,np.log(theta[:4])+.03,jac=problem.jac,bounds=(np.log(lo[:4]),np.log(hi[:4])),
        max_nfev=180,ftol=1e-12,xtol=1e-12,gtol=1e-12)
    assert fitted.success and np.max(abs(fitted.fun))<1e-8
    np.testing.assert_allclose(np.exp(fitted.x),theta[:4],rtol=1e-4)


def test_forecast_configuration_cannot_change_fit():
    c=deepcopy(CFG);c['multistarts']=0;c['affine_projection_trials']=2
    a=fit_case((c,0,'low_ligand','hourly_offset','unknown'))
    c['forecast_hours']=[100,200]
    assert fit_case((c,0,'low_ligand','hourly_offset','unknown'))==a


def test_fixed_row_scaling_keeps_rank_and_offset_coordinates():
    theta=truth_theta(CFG,'low_ligand');t=[-2,-1,0];_,y=integrate(theta,t,CFG);B=np.median(y,axis=0)
    p=PrehistoryProblem(t,y,B,'unknown',theta,CFG);z=encode(theta,B,'unknown')
    np.testing.assert_allclose(decode(z,B,'unknown',theta),theta)
    assert np.linalg.matrix_rank(p.jac(z))<=6
    np.testing.assert_array_equal(p.jac(z)[:,6],np.tile([1,0],3))


@pytest.mark.parametrize('bad_times',[[-1,1],[-2,-2],[-3,0]])
def test_invalid_or_future_times_rejected(bad_times):
    theta=truth_theta(CFG,'low_ligand')
    with pytest.raises(ValueError):
        p=PrehistoryProblem(bad_times,np.ones((2,2)),np.ones(2),'known',theta,CFG)
        p.fun(encode(theta,np.ones(2),'known'))


def test_equilibrium_clock_is_unobservable_but_forecast_constant():
    from synthetic_identifiability import net
    state=net(CFG).uniform();signals=[]
    for k in [.005,.05,.5]:
        theta=np.r_[state,k,100,200,20,10];_,y=integrate(theta,[-2,0,2],CFG);signals.append(y)
    for y in signals:np.testing.assert_allclose(y/signals[0][0],np.ones((3,2)),rtol=0,atol=CFG['audit_observation_tolerance'])


def test_forecast_envelope_and_oracle_scoring():
    c=deepcopy(CFG);c['multistarts']=0;c['affine_projection_trials']=0
    fit=fit_case((c,0,'low_ligand','hourly_offset','unknown'));forecast=forecast_case(fit,c,'frozen')
    assert forecast['fit_sha256']=='frozen' and forecast['oracle_forecast_mae']<1e-8
    assert not forecast['tubes']['exact']['ambiguous']
    assert forecast['tubes']['exact']['maximum_pair_forecast_separation']==0
