"""Pooling synthetic traces with common clock and shared or unshared optics."""
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from embryo.regulation import RegulatoryNetwork


def truth_state(cfg,n,diversity):
    return (np.asarray(cfg['truth_states'][:n],dtype=float) if diversity=='heterogeneous'
            else np.tile(cfg['repeated_state'],(n,1)).astype(float))


def expanded_optics(gain,background,n):
    return (np.broadcast_to(gain,(n,2)).copy(),np.broadcast_to(background,(n,2)).copy())


def integrate(initial_state,clock,gain,background,times,cfg,sensitivity=False):
    state=np.asarray(initial_state,dtype=float);times=np.asarray(times,dtype=float);n=len(state)
    gain,background=expanded_optics(gain,background,n)
    if state.shape!=(n,3) or not np.isfinite(state).all() or np.any(state<=0) or not np.isfinite(clock) or clock<=0:
        raise ValueError('Invalid initial state or common clock')
    if not np.isfinite(gain).all() or not np.isfinite(background).all() or np.any(gain<=0) or np.any(background<0):
        raise ValueError('Invalid optical coefficients')
    if times.ndim!=1 or not len(times) or not np.isfinite(times).all() or np.any(np.diff(times)<=0) or times[0]<cfg['initial_hour']:
        raise ValueError('Invalid observation times')
    model=RegulatoryNetwork(np.eye(n),**cfg['parameters']);p=cfg['parameters'];dim=3*n
    def vector_rhs(x):return model.rhs(x.reshape(n,3).T.ravel()).reshape(3,n).T
    def local_jacobian(x):
        N,G,F=x.reshape(n,3).T;z=F*G/p['K']**2
        slope=-2*p['alpha']*z/(1+z*z)**2/p['K']**2
        J=np.zeros((n,3,3));J[:,0,0]=-1;J[:,0,1]=slope*F;J[:,0,2]=slope*G
        J[:,1,0]=-2*F*N/(1+N*N)**2/p['tau_g'];J[:,1,1]=-1/p['tau_g'];J[:,1,2]=1/(1+N*N)/p['tau_g']
        J[:,2,0]=1/p['tau_f'];J[:,2,2]=-1/p['tau_f']
        return J
    if sensitivity:
        initial_S=np.array([np.diag(row) for row in state]);y0=np.r_[state.ravel(),initial_S.ravel()]
        def rhs(t,y):return np.r_[clock*vector_rhs(y[:dim]).ravel(),
            (clock*np.einsum('nij,njk->nik',local_jacobian(y[:dim]),y[dim:].reshape(n,3,3))).ravel()]
    else:
        y0=state.ravel()
        def rhs(t,y):return clock*vector_rhs(y).ravel()
    sol=solve_ivp(rhs,(cfg['initial_hour'],float(times[-1])),y0,t_eval=times,
        method='DOP853',rtol=cfg['rtol'],atol=cfg['atol'])
    if not sol.success or not np.isfinite(sol.y).all() or np.any(sol.y[:dim]<=0):raise ValueError('Invalid forward integration')
    states=sol.y[:dim].T.reshape(-1,n,3);prediction=background+gain*states[:,:,:2]
    if not sensitivity:return states,prediction
    S=sol.y[dim:].T.reshape(-1,n,3,3)
    clock_sensitivity=np.array([(t-cfg['initial_hour'])*clock*vector_rhs(row.ravel()) for t,row in zip(times,states)])
    return states,prediction,S,clock_sensitivity


def encode(state,clock,gain,background,optics,scale):
    n=len(state);gain,background=expanded_optics(gain,background,n)
    if optics=='shared':
        if not np.array_equal(gain,np.tile(gain[0],(n,1))) or not np.array_equal(background,np.tile(background[0],(n,1))):
            raise ValueError('Shared model requires identical optics')
        gain=gain[0];background=background[0]
    elif optics!='unshared':raise ValueError('Unknown optics policy')
    return np.r_[np.log(np.asarray(state).ravel()),np.log(clock),np.log(gain.ravel()),(background/scale).ravel()]


def decode(z,n,optics,scale):
    z=np.asarray(z,dtype=float);o=2 if optics=='shared' else 2*n
    if z.shape!=(3*n+1+2*o,) or not np.isfinite(z).all():raise ValueError('Invalid optimization vector')
    state=np.exp(z[:3*n]).reshape(n,3);clock=float(np.exp(z[3*n]));gain=np.exp(z[3*n+1:3*n+1+o]);bg=z[3*n+1+o:]
    if optics=='shared':gain,bg=expanded_optics(gain,bg*scale,n)
    else:gain=gain.reshape(n,2);bg=bg.reshape(n,2)*scale
    return state,clock,gain,bg


class JointPrehistory:
    def __init__(self,times,observed,baseline,optics,cfg):
        self.times=np.asarray(times,dtype=float);self.observed=np.asarray(observed,dtype=float);self.baseline=np.asarray(baseline,dtype=float)
        self.n=len(self.baseline);self.optics=optics;self.cfg=cfg;self.scale=np.median(self.baseline,axis=0);self.cache=None
        if self.observed.shape!=(len(self.times),self.n,2) or self.baseline.shape!=(self.n,2) or not np.isfinite(self.observed).all() or not np.isfinite(self.baseline).all() or np.any(self.baseline<=0):
            raise ValueError('Invalid prehistory arrays')
        if np.any(self.times>0) or optics not in ['shared','unshared']:raise ValueError('Predata or optics invalid')

    def evaluate(self,z):
        if self.cache is not None and np.array_equal(z,self.cache[0]):return self.cache[1:]
        state,clock,gain,bg=decode(z,self.n,self.optics,self.scale)
        states,pred,S,Sk=integrate(state,clock,gain,bg,self.times,self.cfg,True)
        J=np.zeros((*pred.shape,len(z)))
        for i in range(self.n):
            J[:,i,:,3*i:3*i+3]=S[:,i,:2,:]*gain[i,None,:,None]
            J[:,i,:,3*self.n]=Sk[:,i,:2]*gain[i]
            if self.optics=='shared':gi=3*self.n+1;bi=gi+2
            else:gi=3*self.n+1+2*i;bi=3*self.n+1+2*self.n+2*i
            for m in range(2):
                J[:,i,m,gi+m]=gain[i,m]*states[:,i,m];J[:,i,m,bi+m]=self.scale[m]
        residual=((pred-self.observed)/self.baseline).ravel()
        jac=(J/self.baseline[None,:,:,None]).reshape(len(residual),len(z))
        self.cache=(np.array(z).copy(),residual,jac)
        return residual,jac
    def fun(self,z):return self.evaluate(z)[0]
    def jac(self,z):return self.evaluate(z)[1]

    def bounds(self):
        c=self.cfg;n=self.n
        lower=encode(np.tile(np.asarray(c['state_bounds'])[:,0],(n,1)),c['clock_bounds'][0],
            [c['gain_bounds'][0]]*2,[0.,0.],self.optics,self.scale)
        upper=encode(np.tile(np.asarray(c['state_bounds'])[:,1],(n,1)),c['clock_bounds'][1],
            [c['gain_bounds'][1]]*2,c['background_caps'],self.optics,self.scale)
        return lower,upper


def candidate(identifier,z,source,optimizer,problem):
    state,clock,gain,bg=decode(z,problem.n,problem.optics,problem.scale)
    _,pred=integrate(state,clock,gain,bg,problem.times,problem.cfg)
    residual=(pred-problem.observed)/problem.baseline;lo,hi=problem.bounds()
    if np.any(z<lo-1e-10) or np.any(z>hi+1e-10):raise ValueError('Candidate outside declared bounds')
    return dict(id=identifier,source=source,initial_state=state.tolist(),clock=clock,gain=gain.tolist(),background=bg.tolist(),
        training_prediction=pred.tolist(),max_training_residual=float(np.max(abs(residual))),rmse_training_residual=float(np.sqrt(np.mean(residual**2))),
        optimizer=optimizer,active_bounds=int(np.count_nonzero(np.isclose(z,lo,rtol=0,atol=1e-6)|np.isclose(z,hi,rtol=0,atol=1e-6))))


def fit_model(cfg,index,n,diversity,schedule,optics,observed,baseline,embedded=None):
    times=cfg['schedules'][schedule];problem=JointPrehistory(times,observed,baseline,optics,cfg)
    truth=truth_state(cfg,n,diversity);z0=encode(truth,cfg['clock'],cfg['gain'],cfg['background'],optics,problem.scale)
    lo,hi=problem.bounds();_,J=problem.evaluate(z0);_,singular,V=np.linalg.svd(J,full_matrices=True)
    rank={str(t):int(np.count_nonzero(singular>singular[0]*t)) for t in cfg['rank_relative_thresholds']}
    rows=[candidate('oracle',z0,'oracle',dict(success=True,status='generating_parameters',nfev=0),problem)]
    rng=np.random.default_rng(cfg['random_seed']+index*2+(optics=='unshared'));failures=[]
    for i in range(cfg['multistarts']):
        if i<2:z=z0+(-1 if i==0 else 1)*.5*V[-1]
        else:
            shift=rng.normal(0,cfg['start_log_standard_deviation'],size=len(z0));offset=3*n+1+(2 if optics=='shared' else 2*n)
            shift[offset:]*=.1;z=z0+shift
        z=np.clip(z,lo+1e-9,hi-1e-9)
        try:
            fit=least_squares(problem.fun,z,jac=problem.jac,bounds=(lo,hi),max_nfev=cfg['max_nfev'],
                ftol=cfg['optimizer_tolerance'],xtol=cfg['optimizer_tolerance'],gtol=cfg['optimizer_tolerance'])
            rows.append(candidate(f'fit-{i}',fit.x,'multistart',dict(success=bool(fit.success),status=int(fit.status),
                nfev=int(fit.nfev),cost=float(fit.cost),optimality=float(fit.optimality)),problem))
        except (ValueError,FloatingPointError) as error:failures.append(dict(id=f'fit-{i}',error=str(error)))
    probe_attempts=0
    for direction in range(min(cfg['probe_directions'],len(z0))):
        for sign in [-1,1]:
            for tube,budget in cfg['tubes'].items():
                for backtrack in range(cfg['probe_backtracks']):
                    step=cfg['probe_initial_step']*2.**(-backtrack);z=z0+sign*step*V[-1-direction];probe_attempts+=1
                    if np.any(z<lo) or np.any(z>hi):continue
                    if np.max(abs(problem.fun(z)))<=budget:
                        rows.append(candidate(f'probe-{direction}-{sign}-{tube}',z,'local_probe',
                            dict(success=True,status='predata_admissible_probe',nfev=backtrack+1,tube=tube,step=step),problem));break
    mapping={}
    if embedded is not None:
        for old in embedded['candidates']:
            if old['id']=='oracle':mapping[old['id']]='oracle';continue
            identifier='shared::'+old['id'];mapping[old['id']]=identifier
            z=encode(old['initial_state'],old['clock'],old['gain'],old['background'],optics,problem.scale)
            row=candidate(identifier,z,'shared_embedding',dict(success=True,status='exact_physical_embedding',nfev=0),problem)
            # Preserve the exact supplied physical coefficients, avoiding log round-trip drift.
            for key in ['initial_state','clock','gain','background','training_prediction','max_training_residual','rmse_training_residual']:
                row[key]=old[key]
            rows.append(row)
    return dict(id=f'n{n}__{diversity}__{schedule}__{optics}',n=n,diversity=diversity,schedule=schedule,optics=optics,
        pre_hours=times,observed=observed.tolist(),baseline=baseline.tolist(),optical_scale=problem.scale.tolist(),
        unknown_parameters=len(z0),singular_values=singular.tolist(),local_rank=rank,candidates=rows,failures=failures,
        probe_attempts=probe_attempts,shared_embedding_map=mapping)


def fit_group(job):
    cfg,index,n,diversity,schedule=job;state=truth_state(cfg,n,diversity)
    _,observed=integrate(state,cfg['clock'],cfg['gain'],cfg['background'],cfg['schedules'][schedule],cfg)
    baseline=np.median(observed,axis=0)
    shared=fit_model(cfg,index,n,diversity,schedule,'shared',observed,baseline)
    unshared=fit_model(cfg,index,n,diversity,schedule,'unshared',observed,baseline,shared)
    return shared,unshared


def forecast_model(fit,cfg,fit_hash):
    n=fit['n'];times=cfg['forecast_hours'];B=np.asarray(fit['baseline']);rows=[]
    for c in fit['candidates']:
        state,pred=integrate(c['initial_state'],c['clock'],c['gain'],c['background'],times,cfg)
        rows.append(dict(id=c['id'],state=state.tolist(),prediction=pred.tolist()))
    _,true=integrate(truth_state(cfg,n,fit['diversity']),cfg['clock'],cfg['gain'],cfg['background'],times,cfg)
    tubes={}
    for name,budget in cfg['tubes'].items():
        ids=[c['id'] for c in fit['candidates'] if c['max_training_residual']<=budget]
        table=np.array([c['prediction'] for c in rows if c['id'] in ids]);low=table.min(axis=0);high=table.max(axis=0);width=(high-low)/B
        maximum=float(width.max());first4=float(width[:,:4,:].max());where=np.unravel_index(np.argmax(width),width.shape)
        tubes[name]=dict(candidate_ids=ids,min_prediction=low.tolist(),max_prediction=high.tolist(),
            maximum_pair_forecast_separation=maximum,first_four_forecast_separation=first4,
            ambiguous=maximum>cfg['forecast_ambiguity_threshold'],first_four_ambiguous=first4>cfg['forecast_ambiguity_threshold'],
            witness=dict(first=ids[int(table[:,where[0],where[1],where[2]].argmin())],
                second=ids[int(table[:,where[0],where[1],where[2]].argmax())],cell=int(where[1]),
                forecast_hour=times[where[0]],reporter=['Nanog','Gata6'][where[2]]))
    return dict(id=fit['id'],fit_sha256=fit_hash,candidates=rows,truth_prediction=true.tolist(),
        constant_prediction=np.tile(B,(len(times),1,1)).tolist(),tubes=tubes)
