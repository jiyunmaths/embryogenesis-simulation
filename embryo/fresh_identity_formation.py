"""Fresh unbiased chemical preparations with full finite shared ligand dynamics.

This adapts the qualified intact formation update without running its other
kinetic interventions.  Noise-on and noise-off conditions share constitutive
equations; only G/N/R Langevin increments differ.  No identity labels, initial
heterogeneity, spatial input or fate-specific coefficients are introduced.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import csc_matrix

from embryo.noise_formation import cell_terms, ligand_production
from embryo.progenitor_formation import production_bounds
from embryo.tristable import TristableCircuit, _hill_derivative


CONDITIONS=['noise_on','noise_off']


def validate(cfg):
    if cfg['conditions']!=CONDITIONS or cfg['coarse_factor']!=2:
        raise ValueError('Paired timesteps and exactly noise-on/noise-off conditions required')
    h=cfg['fine_step'];clocks=[cfg['duration'],cfg['noise_stop'],cfg['sample_interval'],
        cfg['readout_window'],*cfg['readout_times']]
    if not(h>0 and cfg['omega']>0 and cfg['cells']>=1 and cfg['populations']>=1
        and 0<cfg['noise_stop']<cfg['duration'] and cfg['sample_interval']>0
        and cfg['readout_window']>0 and cfg['readout_times']==sorted(set(cfg['readout_times']))
        and cfg['readout_times'][0]>=cfg['readout_window']
        and cfg['readout_times'][-1]==cfg['duration']
        and all(np.isclose(t/(2*h),round(t/(2*h)),rtol=0,atol=1e-10) for t in clocks)):
        raise ValueError('All formation and observation clocks must align with both timesteps')
    if any(not np.isclose(t/cfg['sample_interval'],round(t/cfg['sample_interval']),rtol=0,atol=1e-10)
           for t in [cfg['duration'],*cfg['readout_times'],cfg['readout_window']]):
        raise ValueError('Readout windows must align with saved sample times')
    x=np.asarray(cfg['initial_cell'],float)
    if not(x.shape==(4,) and np.isfinite(x).all() and(x>=0).all() and x[3]<=1
           and np.isfinite(cfg['initial_ligand']) and cfg['initial_ligand']>0):
        raise ValueError('One physical homogeneous progenitor and positive ligand required')


def initial_arrays(cfg,ids):
    ids=np.asarray(ids,int)
    x=np.broadcast_to(np.asarray(cfg['initial_cell'],float),(len(ids),cfg['cells'],4)).copy()
    F=np.full(x.shape[:-1],cfg['initial_ligand'],float)
    return dict(x=x,F=F,ids=ids,capacities=np.ones(cfg['cells']),initial_total=F.sum(-1))


class Ensemble:
    """One timestep, vectorized over two conditions and the batch preparations."""
    def __init__(self,cfg,initial):
        self.cfg=cfg;self.B=production_bounds(cfg['parameters'])
        self.x=np.broadcast_to(initial['x'],(2,)+initial['x'].shape).copy()
        self.F=np.broadcast_to(initial['F'],self.x.shape[:-1]).copy()
        self.initial_total=self.F.sum(-1)
        self.P=np.zeros(self.F.shape[:-1]);self.D=np.zeros_like(self.P)
        self.integral_GN=np.zeros(self.x.shape[:-1]+(2,))
        self.integral_compensation=np.zeros_like(self.integral_GN)
        self.hits=np.zeros(self.P.shape+(4,),np.int64);self.upper_hits=np.zeros_like(self.hits)
        self.correction=np.zeros_like(self.hits,float)
        self.max_budget=np.zeros(2);self.max_shared=np.zeros(2)
        self.all_physical=np.ones(2,bool);self.steps=0
        self.max_noiseoff_cell_spread=self.max_noiseoff_preparation_spread=0.
        self.max_noiseoff_root_motion=0.

    def step(self,dt,xi,noise_on):
        cfg=self.cfg;x,F=self.x,self.F;p=cfg['parameters'];l=cfg['ligand_parameters']
        pg,dg,pn,dn,pr,dr,de=cell_terms(p,*np.moveaxis(x,-1,0),F)
        new=np.empty_like(x)
        for j,(prod,loss) in enumerate([(pg,dg),(pn,dn),(pr,dr)]):
            new[...,j]=x[...,j]+dt*(prod-loss)
            if noise_on:
                # Keep the intact old-kernel floating-point operation order.
                new[0,...,j]+=np.sqrt(dt*(prod[0]+loss[0])*(1/cfg['omega']))*xi[...,j]
        new[...,3]=x[...,3]+dt*de
        delta=-np.minimum(new,0.);hits=new<0
        delta[...,3]+=np.maximum(new[...,3]-1.,0.);hits[...,3]|=new[...,3]>1.
        self.hits+=hits.sum(-2);self.correction+=delta.sum(-2)
        self.upper_hits+=(new>self.B).sum(-2)
        np.maximum(new,0.,out=new);np.minimum(new[...,3],1.,out=new[...,3])
        q=ligand_production(l,x[...,1]);dF=q.mean(-1,keepdims=True)-l['kdf']*F
        self.P+=dt*q.sum(-1);self.D+=dt*l['kdf']*F.sum(-1)
        self.x,self.F=new,F+dt*dF
        # This extra diagnostic primitive uses compensated summation so that
        # late ten-unit window differences do not lose their low-order bits.
        # The qualified direct block/window accumulators remain unchanged.
        increment=dt*new[...,:2]-self.integral_compensation
        total=self.integral_GN+increment
        self.integral_compensation=(total-self.integral_GN)-increment
        self.integral_GN=total;self.steps+=1
        scale=np.maximum.reduce([self.initial_total,abs(self.P),abs(self.D)])
        residual=abs(self.F.sum(-1)-self.initial_total-self.P+self.D)/scale
        self.max_budget=np.maximum(self.max_budget,residual.max(-1))
        self.max_shared=np.maximum(self.max_shared,np.ptp(self.F,axis=-1).max(-1))
        self.max_noiseoff_cell_spread=max(self.max_noiseoff_cell_spread,float(np.ptp(new[1],axis=-2).max()))
        self.max_noiseoff_preparation_spread=max(self.max_noiseoff_preparation_spread,float(np.ptp(new[1],axis=0).max()))
        self.max_noiseoff_root_motion=max(self.max_noiseoff_root_motion,
            float(abs((new[1]-np.asarray(cfg['initial_cell']))/self.B).max()))
        for condition in range(2):
            physical=bool(np.isfinite(new[condition]).all() and np.isfinite(self.F[condition]).all()
                and(new[condition]>=0).all() and(self.F[condition]>=0).all() and(new[condition,...,3]<=1).all())
            self.all_physical[condition]&=physical
            if not physical:raise FloatingPointError('Nonphysical fresh-formation state')


def simulate(cfg,batch,progress=None):
    """Two Brownian-paired clocks; all front samples and budgets start explicitly.

    State axes are (clock, sample including zero, condition, preparation, cell,
    coordinate).  Quadratures use the existing poststep Euler convention.
    Gaussian streams never draw after noise_stop.  The coarse draw is the
    original xi, not a rounded recombination of the two fine draws.
    """
    validate(cfg);ids=np.asarray(batch['ids'],int)
    if ids.ndim!=1 or not len(ids) or len(np.unique(ids))!=len(ids) or(ids<0).any() or(ids>=cfg['populations']).any():
        raise ValueError('Distinct registered preparation IDs required')
    initial=initial_arrays(cfg,ids);fine,coarse=[Ensemble(cfg,initial) for _ in range(2)]
    systems=[fine,coarse];h=cfg['fine_step'];steps=round(cfg['duration']/h)
    sample=round(cfg['sample_interval']/h);window=round(cfg['readout_window']/h);stop=round(cfg['noise_stop']/h)
    marks={round(t/h):i for i,t in enumerate(cfg['readout_times'])};S=steps//sample;T=len(marks);P=len(ids);n=cfg['cells']
    shape=(2,P,n)
    out=dict(times=np.arange(S+1)*cfg['sample_interval'],ids=ids,dt=np.array([h,2*h]),
        conditions=np.array(CONDITIONS),capacities=np.ones(n),initial_total=fine.initial_total.copy(),
        state=np.empty((2,S+1)+shape+(4,)),ligand=np.empty((2,S+1)+shape),
        block_GN=np.zeros((2,S+1)+shape+(2,)),integral_GN=np.empty((2,S+1)+shape+(2,)),
        production=np.empty((2,S+1,2,P)),degradation=np.empty((2,S+1,2,P)),
        window_GN=np.empty((2,T)+shape+(2,)),old_state=np.empty((2,T)+shape+(4,)),
        old_ligand=np.empty((2,T)+shape),last_xi=np.empty((2,T,P,n,3)),
        last_bridge=np.empty((T,P,n,3)),last_noise_on=np.empty((2,T),bool))
    def save(index):
        for ri,s in enumerate(systems):
            for field,value in [('state',s.x),('ligand',s.F),('integral_GN',s.integral_GN),('production',s.P),('degradation',s.D)]:out[field][ri,index]=value
    save(0)
    rng=np.random.Generator(np.random.PCG64(batch['noise_seed']))
    bridge=np.random.Generator(np.random.PCG64(batch['bridge_seed']))
    zeros=np.zeros((P,n,3));block=np.zeros((2,)+shape+(2,));average=np.zeros_like(block)
    for k in range(1,steps//2+1):
        on=2*k<=stop;xi=rng.standard_normal(zeros.shape) if on else zeros
        zeta=bridge.standard_normal(zeros.shape) if on else zeros
        draws=[(xi+zeta)/np.sqrt(2),(xi-zeta)/np.sqrt(2)] if on else[zeros,zeros]
        for sub in range(2):
            tick=2*k-1+sub;oldx,oldF=fine.x,fine.F
            fine.step(h,draws[sub],on);block[0]+=h*fine.x[...,:2]
            if sub==1:
                oldcoarse,oldcoarseF=coarse.x,coarse.F
                coarse.step(2*h,xi,on);block[1]+=2*h*coarse.x[...,:2]
            if any(0<=m-tick<window for m in marks):
                average[0]+=h*fine.x[...,:2]
                if sub==1:average[1]+=2*h*coarse.x[...,:2]
            if tick in marks:
                j=marks[tick];out['window_GN'][:,j]=average/cfg['readout_window'];average.fill(0.)
                out['old_state'][:,j]=np.stack([oldx,oldcoarse]);out['old_ligand'][:,j]=np.stack([oldF,oldcoarseF])
                out['last_xi'][:,j]=np.stack([draws[sub],xi]);out['last_bridge'][j]=zeta;out['last_noise_on'][:,j]=on
            if tick%sample==0:
                j=tick//sample;save(j);out['block_GN'][:,j]=block/cfg['sample_interval'];block.fill(0.)
                if progress and tick%(5*sample)==0:progress(tick*h)
    out.update(hits=np.stack([s.hits for s in systems]),correction=np.stack([s.correction for s in systems]),
        upper_hits=np.stack([s.upper_hits for s in systems]),steps=np.array([s.steps for s in systems]),
        max_budget=np.stack([s.max_budget for s in systems]),max_shared=np.stack([s.max_shared for s in systems]),
        max_noiseoff_cell_spread=np.array([s.max_noiseoff_cell_spread for s in systems]),
        max_noiseoff_preparation_spread=np.array([s.max_noiseoff_preparation_spread for s in systems]),
        max_noiseoff_root_motion=np.array([s.max_noiseoff_root_motion for s in systems]),
        all_physical=np.stack([s.all_physical for s in systems]),
        final_state=np.stack([s.x for s in systems]),final_ligand=np.stack([s.F for s in systems]),
        final_production=np.stack([s.P for s in systems]),final_degradation=np.stack([s.D for s in systems]),
        cell_steps=np.array([s.steps*n for s in systems]),cell_time=np.full(2,n*cfg['duration']))
    return out


def homogeneous_reference(cfg,method='Radau',rtol=1e-11,atol=1e-13):
    """Cheap independent adaptive trajectory for the noise-off homogeneous state.

    One intracellular GNRE and one shared ligand are sufficient by exact
    homogeneous symmetry.  Ligand production/loss counters retain the full
    n-compartment amount units.  This does not validate noisy trajectories.
    """
    if method not in ['BDF','Radau']:raise ValueError('Declared adaptive method required')
    p,l=cfg['parameters'],cfg['ligand_parameters'];n=cfg['cells'];cell=TristableCircuit(p,cfg['initial_ligand'])
    y0=np.r_[cfg['initial_cell'],cfg['initial_ligand'],np.zeros(4)]
    def rhs(t,y):
        x,F=y[:4],y[4];q=ligand_production(l,x[1])
        return np.r_[cell.rhs(x,F),q-l['kdf']*F,x[:2],n*q,n*l['kdf']*F]
    def jac(t,y):
        J=np.zeros((9,9));J[:4,:4]=cell.jacobian(y[:4],y[4]);J[:4,4]=cell.signal_derivative(y[:4],y[4])
        qprime=l['vsf']*_hill_derivative(y[1],l['Kaf'],l['z'])
        J[4,1]=qprime;J[4,4]=-l['kdf'];J[5,0]=J[6,1]=1.;J[7,1]=n*qprime;J[8,4]=n*l['kdf']
        return csc_matrix(J)
    times=np.arange(round(cfg['duration']/cfg['sample_interval'])+1)*cfg['sample_interval']
    sol=solve_ivp(rhs,(0.,cfg['duration']),y0,method=method,jac=jac,
        rtol=rtol,atol=atol,t_eval=times)
    if not sol.success or sol.t[-1]!=cfg['duration']:raise RuntimeError(sol.message)
    return dict(times=sol.t,state=sol.y.T,method=method,nfev=sol.nfev,njev=sol.njev,nlu=sol.nlu,
        initial_amount=n*cfg['initial_ligand'],scope='Homogeneous noise-off symmetry reduction only')
