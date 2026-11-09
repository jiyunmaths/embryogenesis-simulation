"""Equilibrium and local stability diagnostics for frozen amount networks.

Ligand clearance is retained exactly. The steady transport response W is not
row-normalised: uniform input need not give uniform extracellular concentration.
These root searches find candidates, not basins or a complete attractor atlas.
"""
import numpy as np
from scipy.linalg import expm
from scipy.optimize import least_squares, root, brentq
from .regulatory_response import network, THRESHOLDS
from .regulatory_context import concentration_equations


class FrozenEquilibria:
    def __init__(self, snapshot):
        self.snapshot=snapshot;self.model=network(snapshot);self.n=self.model.n
        c=snapshot['config'];self.alpha=c['alpha'];self.K=c['K']
        self.H=np.diag(c['theta']*self.model.capacities+np.asarray(snapshot['uptake']))+c['length_squared']*self.model.laplacian
        self.W=np.linalg.solve(self.H,np.diag(snapshot['secretion']))
        if not np.isfinite(self.W).all() or np.min(self.W)<-1e-12:
            raise ValueError('Invalid steady ligand response')
        self.rhs_c,self.jac_c,_=concentration_equations(snapshot)

    def lift(self,N):
        F=self.W@N;return np.r_[N,F/(1+N*N),F]

    def reduced(self,logN):
        N=np.exp(logN);F=self.W@N;h=(1+N*N)**2;s=(F/self.K)**4
        return self.alpha*h/(h+s)-N

    def reduced_jacobian(self,logN):
        N=np.exp(logN);F=self.W@N;h=(1+N*N)**2;s=(F/self.K)**4
        # d/dN of alpha*h/(h+s), including the nonlocal ligand response.
        diagonal=self.alpha*(4*N*(1+N*N))*s/(h+s)**2-1.
        nonlocal_slope=-self.alpha*h/(h+s)**2*4*F**3/self.K**4
        return (np.diag(diagonal)+nonlocal_slope[:,None]*self.W)*N[None,:]

    def intermediate_seed(self):
        gain=float(np.median(self.W.sum(1)))
        x=brentq(lambda N:self.alpha/(1+(gain*gain*N*N/(self.K**2*(1+N*N)))**2)-N,1e-12,self.alpha)
        return np.full(self.n,x)

    def dynamics(self,y):
        a=np.asarray(y)*self.model.scale
        return self.model.rhs(a)/self.model.scale

    def diagnostics(self,y,settings):
        y=np.asarray(y,float)
        if y.shape!=(3*self.n,) or not np.isfinite(y).all() or np.any(y<=0):
            raise ValueError('Positive finite complete concentration state required')
        f=self.dynamics(y);rel=float(np.max(abs(f)/np.maximum(y,settings['relative_floor'])))
        # Exclude budget integrals and the disconnected reservoir: both have
        # zero eigenvalues unrelated to the stability of tissue chemistry.
        J=self.model.jacobian(y*self.model.scale)*self.model.scale[None,:]/self.model.scale[:,None]
        independent=self.jac_c(0.,np.r_[y,np.zeros(3)])[:3*self.n,:3*self.n]
        discrepancy=float(np.max(abs(J-independent))/max(1.,float(abs(J).max())))
        if discrepancy>settings['jacobian_limit']:raise ValueError('Independent Jacobians disagree')
        eig=np.linalg.eigvals(J);other=np.linalg.eigvals(independent)
        margin=settings['stability_margin'];abscissa=float(eig.real.max())
        stable='stable' if abscissa < -margin else 'unstable' if abscissa>margin else 'unresolved'
        spectra_error=abs(abscissa-float(other.real.max()))
        if spectra_error>settings['eigenvalue_limit'] or np.sum(eig.real>margin)!=np.sum(other.real>margin):
            raise ValueError('Independent stability spectra disagree')
        return dict(relative_rhs=rel,absolute_rhs=float(abs(f).max()),jacobian_discrepancy=discrepancy,
            leading_real=abscissa,unstable_modes=int(np.sum(eig.real>margin)),near_zero_modes=int(np.sum(abs(eig.real)<=margin)),
            local_spectrum=stable,steady=bool(rel<settings['steady_relative'] and abs(f).max()<settings['steady_absolute']),
            eigenspectrum_error=float(spectra_error),profiles={f'{lo:g}/{hi:g}':self.model.kinetics.classify(y,(lo,hi)).tolist() for lo,hi in THRESHOLDS}),eig,J

    def candidate(self,seed,settings):
        seed=np.asarray(seed,float)
        if seed.shape!=(self.n,) or np.any(seed<=0) or np.any(seed>=self.alpha):
            raise ValueError('Root seed must lie inside physical N interval')
        result=least_squares(self.reduced,np.log(seed),jac=self.reduced_jacobian,
            bounds=(np.full(self.n,-30.),np.full(self.n,np.log(self.alpha))),
            ftol=settings['root_tolerance'],xtol=settings['root_tolerance'],gtol=settings['root_tolerance'],
            max_nfev=settings['root_max_evaluations'])
        N=np.exp(result.x);y=self.lift(N);d,eig,J=self.diagnostics(y,settings)
        d.update(optimizer_success=bool(result.success),optimizer_message=str(result.message),nfev=result.nfev,
                 reduced_residual=float(abs(self.reduced(result.x)).max()),accepted=False)
        if not result.success or not d['steady']:
            d['failure']='Root budget exhausted or residual gate failed';return y,eig,d
        size=3*self.n
        def f(logy):return self.rhs_c(0.,np.r_[np.exp(logy),np.zeros(3)])[:size]
        def jac(logy):
            trial=np.exp(logy);return self.jac_c(0.,np.r_[trial,np.zeros(3)])[:size,:size]*trial[None,:]
        independent=root(f,np.log(y),jac=jac,method='hybr',options=dict(xtol=settings['root_tolerance'],maxfev=settings['root_max_evaluations']))
        refined=np.exp(independent.x);fd,feig,_=self.diagnostics(refined,settings)
        difference=float(abs(np.log(refined/y)).max())
        d.update(full_root_success=bool(independent.success),full_root_message=str(independent.message),full_root_difference=difference,
                 full_root_relative_rhs=fd['relative_rhs'],full_root_absolute_rhs=fd['absolute_rhs'])
        # Optimizer status alone is not evidence; verified residual/proximity is.
        d['accepted']=bool(fd['steady'] and difference<settings['root_pair_log_limit'])
        if not d['accepted']:d['failure']='Independent full-state root residual/proximity failed'
        return y,eig,d


def local_passage(model,reference,times,trajectory,settings):
    """One declared linearisation check on saved post-withdrawal data only.

    Compare exp(J dt) with the full nonlinear trajectory for one unit after
    its closest saved state. A successful check supports a local explanation;
    it cannot identify a global basin or promise the final cell assignment.
    """
    times=np.asarray(times);y=np.asarray(trajectory).reshape(len(times),-1);reference=np.asarray(reference)
    if not np.allclose(np.diff(times),times[1]-times[0],rtol=1e-10,atol=1e-12):
        raise ValueError('Uniform saved observation grid required')
    recovery=times>=settings['withdrawal_time'];distance=np.max(abs(np.log(y/reference)),axis=1)
    candidates=np.flatnonzero(recovery);k=candidates[np.argmin(distance[candidates])]
    out=dict(closest_time=float(times[k]),closest_log_distance=float(distance[k]),eligible=False,consistent=False)
    end=times[k]+settings['linear_window'];mask=(times>=times[k]) & (times<=end+1e-12)
    if distance[k]>settings['linear_neighborhood'] or end>times[-1]+1e-12:
        out['reason']='No eligible saved passage/window';return out
    d,eig,J=model.diagnostics(reference,settings)
    if not d['steady'] or d['local_spectrum']!='unstable':
        out['reason']='Reference not an accepted unstable steady state';return out
    Jrelative=J*reference[None,:]/reference[:,None];delta=(y[k]-reference)/reference
    dt=times[mask]-times[k];actual=(y[mask]-reference)/reference
    propagator=expm(Jrelative*(times[1]-times[0]));predicted=np.empty_like(actual);predicted[0]=delta
    for i in range(1,len(predicted)):predicted[i]=propagator@predicted[i-1]
    denominator=max(float(np.linalg.norm(actual,axis=1).max()),settings['linear_amplitude_floor'])
    error=float(np.linalg.norm(predicted-actual,axis=1).max()/denominator)
    nonlinear_max=float(distance[mask].max())
    out.update(eligible=bool(nonlinear_max<settings['linear_neighborhood']),relative_prediction_error=error,window_max_log_distance=nonlinear_max,
        consistent=bool(error<settings['linear_error_limit'] and nonlinear_max<settings['linear_neighborhood']),
        actual_relative_amplitude_initial=float(np.linalg.norm(actual[0])),actual_relative_amplitude_final=float(np.linalg.norm(actual[-1])),
        predicted_relative_amplitude_final=float(np.linalg.norm(predicted[-1])))
    out['departing']=bool(out['consistent'] and out['actual_relative_amplitude_final']>out['actual_relative_amplitude_initial'] and out['predicted_relative_amplitude_final']>out['actual_relative_amplitude_initial'])
    return out
