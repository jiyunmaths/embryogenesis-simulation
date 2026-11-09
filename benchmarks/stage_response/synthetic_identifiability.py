"""Synthetic-only initial-state inference with full evolving ligand dynamics."""
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from embryo.regulation import RegulatoryNetwork


def net(cfg):return RegulatoryNetwork(np.eye(1),**cfg['parameters'])


def integrate(theta,times,cfg,sensitivity=False):
    theta=np.asarray(theta,dtype=float);times=np.asarray(times,dtype=float)
    if theta.shape!=(8,) or not np.isfinite(theta).all() or np.any(theta[:6]<=0) or np.any(theta[6:]<0):
        raise ValueError('Invalid physical parameter vector')
    if times.ndim!=1 or not len(times) or not np.isfinite(times).all() or np.any(np.diff(times)<=0) or times[0]<cfg['initial_hour']:
        raise ValueError('Invalid observation times')
    model=net(cfg);k=theta[3];initial=theta[:3]
    if sensitivity:
        y0=np.r_[initial,np.diag(initial).ravel()]
        def rhs(t,y):return np.r_[k*model.rhs(y[:3]),(k*model.jacobian(y[:3])@y[3:].reshape(3,3)).ravel()]
    else:
        y0=initial
        def rhs(t,y):return k*model.rhs(y)
    if times[-1]==cfg['initial_hour']:
        states=initial[None,:];S=np.diag(initial)[None,:,:] if sensitivity else None
    else:
        sol=solve_ivp(rhs,(cfg['initial_hour'],float(times[-1])),y0,t_eval=times,
            method='DOP853',rtol=cfg['rtol'],atol=cfg['atol'])
        if not sol.success or not np.isfinite(sol.y).all() or np.any(sol.y[:3]<=0):raise ValueError('Invalid integration')
        states=sol.y[:3].T;S=sol.y[3:].T.reshape(-1,3,3) if sensitivity else None
    prediction=theta[6:]+theta[4:6]*states[:,:2]
    if not sensitivity:return states,prediction
    J=np.zeros((len(times),2,8))
    J[:,:,:3]=S[:,:2,:]*theta[None,4:6,None]
    for i,t in enumerate(times):J[i,:,3]=theta[4:6]*(t-cfg['initial_hour'])*k*model.rhs(states[i])[:2]
    J[:,0,4]=theta[4]*states[:,0];J[:,1,5]=theta[5]*states[:,1]
    # Last coordinates are beta/B; columns are scaled in the optimizer below.
    J[:,0,6]=1;J[:,1,7]=1
    return states,prediction,J


def truth_theta(cfg,name):
    t=cfg['truths'][name]
    return np.r_[t['state'],t['clock'],t['gain'],t['background']]


def physical_bounds(cfg,observed,optics,truth):
    lower=np.r_[np.asarray(cfg['state_bounds'])[:,0],cfg['clock_bounds'][0],
                [cfg['gain_bounds'][0]]*2,[0.,0.]]
    upper=np.r_[np.asarray(cfg['state_bounds'])[:,1],cfg['clock_bounds'][1],
                [cfg['gain_bounds'][1]]*2,cfg['background_maximum_fraction_of_minimum_pre_intensity']*np.min(observed,axis=0)]
    if optics=='known':lower[4:]=truth[4:];upper[4:]=truth[4:]
    return lower,upper


def encode(theta,baseline,optics):
    return np.log(theta[:4]) if optics=='known' else np.r_[np.log(theta[:6]),theta[6:]/baseline]


def decode(z,baseline,optics,truth):
    return np.r_[np.exp(z[:4]),truth[4:]] if optics=='known' else np.r_[np.exp(z[:6]),z[6:]*baseline]


class PrehistoryProblem:
    """The objective deliberately accepts no future observations."""
    def __init__(self,pre_hours,observed,baseline,optics,truth,cfg):
        self.times=np.asarray(pre_hours,dtype=float);self.observed=np.asarray(observed,dtype=float)
        self.baseline=np.asarray(baseline,dtype=float);self.optics=optics;self.truth=truth;self.cfg=cfg
        if np.any(self.times>0) or self.observed.shape!=(len(self.times),2) or not np.isfinite(self.observed).all():
            raise ValueError('Expected finite preforecast data only')
        if self.baseline.shape!=(2,) or np.any(self.baseline<=0):raise ValueError('Invalid fixed normalization')
        if optics not in ['known','unknown']:raise ValueError('Unknown optics policy')
        self.cache=None

    def evaluate(self,z):
        if self.cache is not None and np.array_equal(z,self.cache[0]):return self.cache[1:]
        theta=decode(z,self.baseline,self.optics,self.truth)
        _,prediction,J=integrate(theta,self.times,self.cfg,sensitivity=True)
        if self.optics=='known':J=J[:,:,:4]
        else:J[:,:,6:]*=self.baseline[None,None,:]
        residual=((prediction-self.observed)/self.baseline).ravel()
        jac=(J/self.baseline[None,:,None]).reshape(len(residual),-1)
        self.cache=(np.array(z).copy(),residual,jac)
        return residual,jac

    def fun(self,z):return self.evaluate(z)[0]
    def jac(self,z):return self.evaluate(z)[1]


def record_candidate(identifier,theta,source,optimizer,problem,lower,upper):
    theta=np.asarray(theta)
    if np.any(theta<lower-1e-10) or np.any(theta>upper+1e-10):raise ValueError('Candidate outside bounds')
    _,prediction=integrate(theta,problem.times,problem.cfg)
    residual=(prediction-problem.observed)/problem.baseline
    return dict(id=identifier,theta=theta.tolist(),source=source,optimizer=optimizer,
        training_prediction=prediction.tolist(),max_training_residual=float(np.max(abs(residual))),
        rmse_training_residual=float(np.sqrt(np.mean(residual**2))),
        active_lower_bounds=np.flatnonzero(np.isclose(theta,lower,rtol=1e-6,atol=1e-9)).tolist(),
        active_upper_bounds=np.flatnonzero(np.isclose(theta,upper,rtol=1e-6,atol=1e-9)).tolist())


def fit_case(job):
    cfg,case_index,name,schedule,optics=job;truth=truth_theta(cfg,name)
    times=np.array(cfg['schedules'][schedule]);_,observed=integrate(truth,times,cfg)
    baseline=np.median(observed,axis=0)
    problem=PrehistoryProblem(times,observed,baseline,optics,truth,cfg)
    lower,upper=physical_bounds(cfg,observed,optics,truth)
    ztruth=encode(truth,baseline,optics)
    lo=encode(lower if optics=='known' else np.r_[lower[:6],np.zeros(2)],baseline,optics)
    hi=encode(upper,baseline,optics)
    _,J=problem.evaluate(ztruth);_,singular,V=np.linalg.svd(J,full_matrices=True)
    rank={str(c):int(np.count_nonzero(singular>singular[0]*c)) for c in cfg['rank_relative_thresholds']}
    assert all(r<=min(len(times)*2,len(ztruth)) for r in rank.values())
    candidates=[record_candidate('oracle',truth,'oracle',dict(success=True,status='generating_parameters',nfev=0),problem,lower,upper)]
    rng=np.random.default_rng(cfg['random_seed']+case_index)
    failures=[]
    for i in range(cfg['multistarts']):
        if i<2:z=ztruth+(-1 if i==0 else 1)*.5*V[-1]
        else:
            shift=rng.normal(0,cfg['start_log_standard_deviation'],size=len(ztruth))
            if optics=='unknown':shift[6:]*=.2
            z=ztruth+shift
        z=np.clip(z,lo+1e-9,hi-1e-9)
        try:
            fitted=least_squares(problem.fun,z,jac=problem.jac,bounds=(lo,hi),
                max_nfev=cfg['max_nfev'],ftol=cfg['optimizer_tolerance'],xtol=cfg['optimizer_tolerance'],gtol=cfg['optimizer_tolerance'])
            status=dict(success=bool(fitted.success),status=int(fitted.status),nfev=int(fitted.nfev),
                cost=float(fitted.cost),optimality=float(fitted.optimality),message=fitted.message)
            candidates.append(record_candidate(f'fit-{i}',decode(fitted.x,baseline,optics,truth),'multistart',status,problem,lower,upper))
        except (ValueError,FloatingPointError) as error:failures.append(dict(id=f'fit-{i}',error=str(error)))
    if optics=='unknown':
        for i in range(cfg['affine_projection_trials']):
            shape=np.exp(np.log(truth[:4])+rng.uniform(-cfg['affine_projection_log_range'],cfg['affine_projection_log_range'],size=4))
            shape=np.clip(shape,lower[:4],upper[:4]);theta=np.r_[shape,truth[4:]]
            state,_=integrate(theta,times,cfg)
            for m in range(2):
                gain,background=np.linalg.lstsq(np.c_[state[:,m],np.ones(len(times))],observed[:,m],rcond=None)[0]
                theta[4+m]=gain;theta[6+m]=background
            if np.all(theta>=lower) and np.all(theta<=upper):
                candidates.append(record_candidate(f'affine-{i}',theta,'affine_projection',dict(success=True,status='linear_predata_fit',nfev=1),problem,lower,upper))
    return dict(id=f'{name}__{schedule}__{optics}',truth=name,schedule=schedule,optics=optics,
        pre_hours=times.tolist(),observed=observed.tolist(),baseline=baseline.tolist(),lower_bounds=lower.tolist(),upper_bounds=upper.tolist(),
        unknown_parameters=len(ztruth),singular_values=singular.tolist(),local_rank=rank,candidates=candidates,failures=failures,
        source_counts={source:sum(c['source']==source for c in candidates) for source in ['oracle','multistart','affine_projection']})


def forecast_case(fit,cfg,fit_hash):
    times=cfg['forecast_hours'];B=np.array(fit['baseline']);truth=truth_theta(cfg,fit['truth'])
    _,true_prediction=integrate(truth,times,cfg);rows=[]
    for candidate in fit['candidates']:
        state,pred=integrate(candidate['theta'],times,cfg)
        rows.append(dict(id=candidate['id'],state=state.tolist(),prediction=pred.tolist(),
            synthetic_truth_mae=float(np.mean(abs((pred-true_prediction)/B)))))
    tubes={}
    for name,budget in cfg['tubes'].items():
        accepted=[c for c in fit['candidates'] if c['max_training_residual']<=budget]
        ids=[c['id'] for c in accepted];table=np.array([r['prediction'] for r in rows if r['id'] in ids])
        minimum=table.min(axis=0);maximum=table.max(axis=0);width=(maximum-minimum)/B
        spread=float(width.max());where=np.unravel_index(np.argmax(width),width.shape)
        witness=dict(first=ids[int(np.argmin(table[:,where[0],where[1]]))],second=ids[int(np.argmax(table[:,where[0],where[1]]))],
            forecast_hour=times[where[0]],reporter=['Nanog','Gata6'][where[1]])
        theta=np.array([c['theta'] for c in accepted])
        tubes[name]=dict(candidate_ids=ids,nonoracle_candidates=sum(x!='oracle' for x in ids),
            maximum_pair_forecast_separation=spread,minimum_prediction=minimum.tolist(),maximum_prediction=maximum.tolist(),
            ambiguous=spread>cfg['forecast_ambiguity_threshold'],witness=witness,
            parameter_minimum=theta.min(axis=0).tolist(),parameter_maximum=theta.max(axis=0).tolist())
    oracle=next(r for r in rows if r['id']=='oracle')
    return dict(id=fit['id'],fit_sha256=fit_hash,candidates=rows,truth_prediction=true_prediction.tolist(),
        constant_prediction=np.tile(B,(len(times),1)).tolist(),tubes=tubes,
        oracle_forecast_mae=oracle['synthetic_truth_mae'],constant_forecast_mae=float(np.mean(abs((B-true_prediction)/B))))
