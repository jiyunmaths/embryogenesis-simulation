"""Matched stochastic formation with baseline-matched feedback interventions.

No fate labels enter these equations. Interventions alter production functions,
and therefore alter Langevin amplitudes away from their common progenitor.
"""
from __future__ import annotations
import numpy as np
from scipy.integrate import solve_ivp
from embryo.identity_state_map import StateMap
from embryo.noise_formation import cell_terms,hill,ligand_production
from embryo.progenitor_formation import production_bounds

ARMS=['intact','source_constant','self_activation_constant']

def constants(cfg):
    p=cfg['parameters'];root=cfg['initial_cell']
    return (p['vsg2']*hill(root[0],p['Kag2'],p['s']),
            p['vsn2']*hill(root[1],p['Kan'],p['v']),
            ligand_production(cfg['ligand_parameters'],root[1]))

def validate(cfg):
    if cfg['arms']!=ARMS or cfg['context']!='shared' or cfg['coarse_factor']!=2:
        raise ValueError('Declared three arms/shared context/two paired steps required')
    h=cfg['fine_step'];clocks=[cfg['duration'],cfg['noise_stop'],cfg['sample_interval'],cfg['readout_window'],*cfg['readout_times']]
    if h<=0 or cfg['omega']<=0 or not(0<=cfg['noise_stop']<=cfg['duration']) or any(not np.isclose(t/(2*h),round(t/(2*h)),atol=1e-10,rtol=0) for t in clocks):
        raise ValueError('Clocks must align with both paired steps')

def terms(cfg,x,F,fixed=None):
    """A,P,n,[4] with exact parent operations retained for intact arm."""
    p=cfg['parameters'];G,N,R,E=np.moveaxis(x,-1,0)
    pg,dg,pn,dn,pr,dr,de=cell_terms(p,G,N,R,E,F)
    a,b,q0=constants(cfg) if fixed is None else fixed
    pg[2]=(p['vsg1']*hill(E[2],p['Kag1'],p['r'])+a)*(1-hill(N[2],p['Kig'],p['q']))
    pn[2]=(p['vsn1']*(1-hill(E[2],p['Kin1'],p['u']))+b)*(1-hill(G[2],p['Kin2'],p['w']))
    q=ligand_production(cfg['ligand_parameters'],N);q[1]=q0
    dF=q.mean(-1,keepdims=True)-cfg['ligand_parameters']['kdf']*F
    return pg,dg,pn,dn,pr,dr,de,dF,q

class Ensemble:
    def __init__(self,cfg,initial,ids):
        self.cfg=cfg;self.B=production_bounds(cfg['parameters']);self.fixed=constants(cfg)
        self.x=np.broadcast_to(initial['x'][ids],(3,len(ids),cfg['cells'],4)).copy()
        self.F=np.broadcast_to(initial['F'][ids],self.x.shape[:-1]).copy()
        self.initial_total=self.F.sum(-1);self.P=np.zeros(self.F.shape[:-1]);self.D=np.zeros_like(self.P)
        self.hits=np.zeros(self.P.shape+(4,),np.int64);self.upper_hits=np.zeros_like(self.hits);self.correction=np.zeros_like(self.hits,float)
        self.steps=0;self.max_budget=self.max_shared=0.;self.all_physical=True
    def step(self,dt,xi,noise_on):
        x,F=self.x,self.F;pg,dg,pn,dn,pr,dr,de,dF,q=terms(self.cfg,x,F,self.fixed)
        new=np.empty_like(x)
        for j,(prod,loss) in enumerate([(pg,dg),(pn,dn),(pr,dr)]):
            new[...,j]=x[...,j]+dt*(prod-loss)
            if noise_on:new[...,j]+=np.sqrt(dt*(prod+loss)*(1/self.cfg['omega']))*xi[None,...,j]
        new[...,3]=x[...,3]+dt*de
        delta=-np.minimum(new,0.);hits=new<0
        delta[...,3]+=np.maximum(new[...,3]-1.,0.);hits[...,3]|=new[...,3]>1.
        self.hits+=hits.sum(-2);self.correction+=delta.sum(-2);self.upper_hits+=(new>self.B).sum(-2)
        np.maximum(new,0.,out=new);np.minimum(new[...,3],1.,out=new[...,3])
        self.P+=dt*q.sum(-1);self.D+=dt*self.cfg['ligand_parameters']['kdf']*F.sum(-1)
        self.x,self.F=new,F+dt*dF;self.steps+=1
        scale=np.maximum.reduce([self.initial_total,abs(self.P),abs(self.D)])
        self.max_budget=max(self.max_budget,float((abs(self.F.sum(-1)-self.initial_total-self.P+self.D)/scale).max()))
        self.max_shared=max(self.max_shared,float(np.ptp(self.F,axis=-1).max()))
        self.all_physical &= bool(np.isfinite(new).all() and np.isfinite(self.F).all() and(new>=0).all() and(self.F>=0).all() and(new[...,3]<=1).all())
        if not self.all_physical:raise FloatingPointError('Nonphysical feedback-control state')

def simulate(cfg,initial,batch,progress=None,noise=True):
    validate(cfg);ids=batch['ids'];h=cfg['fine_step'];steps=round(cfg['duration']/h)
    sample=round(cfg['sample_interval']/h);window=round(cfg['readout_window']/h);stop=round(cfg['noise_stop']/h)
    marks={round(t/h):i for i,t in enumerate(cfg['readout_times'])}
    systems=[Ensemble(cfg,initial,ids),Ensemble(cfg,initial,ids)];fine,coarse=systems
    rng=np.random.Generator(np.random.PCG64(batch['noise_seed']));bridge=np.random.Generator(np.random.PCG64(batch['bridge_seed']))
    shape=fine.F.shape;S=steps//sample;T=len(marks)
    out=dict(times=np.arange(1,S+1)*cfg['sample_interval'],ids=np.asarray(ids),state=np.empty((2,S)+shape+(4,)),ligand=np.empty((2,S)+shape),block_GN=np.empty((2,S)+shape+(2,)),
        production=np.empty((2,S)+shape[:-1]),degradation=np.empty((2,S)+shape[:-1]),window_GN=np.empty((2,T)+shape+(2,)),old_state=np.empty((2,T)+shape+(4,)),old_ligand=np.empty((2,T)+shape),
        last_xi=np.empty((2,T,len(ids),cfg['cells'],3)),last_bridge=np.empty((T,len(ids),cfg['cells'],3)),last_noise_on=np.empty((2,T),bool))
    block=np.zeros((2,)+shape+(2,));average=np.zeros_like(block);zeros=np.zeros((len(ids),cfg['cells'],3))
    for k in range(1,steps//2+1):
        on=bool(noise and 2*k<=stop)
        xi=rng.standard_normal(zeros.shape) if on else zeros
        zeta=bridge.standard_normal(zeros.shape) if on else zeros
        fine_increments=[(xi+zeta)/np.sqrt(2),(xi-zeta)/np.sqrt(2)] if on else [zeros,zeros]
        for sub in range(2):
            tick=2*k-1+sub;oldx,oldF=fine.x,fine.F
            fine.step(h,fine_increments[sub],on);block[0]+=h*fine.x[...,:2]
            if sub==1:
                coarse_oldx,coarse_oldF=coarse.x,coarse.F
                coarse.step(2*h,xi,on);block[1]+=2*h*coarse.x[...,:2]
            if any(0<=m-tick<window for m in marks):
                average[0]+=h*fine.x[...,:2]
                if sub==1:average[1]+=2*h*coarse.x[...,:2]
            if tick in marks:
                i=marks[tick];out['window_GN'][:,i]=average/cfg['readout_window'];average.fill(0.)
                out['old_state'][:,i]=np.stack([oldx,coarse_oldx]);out['old_ligand'][:,i]=np.stack([oldF,coarse_oldF])
                out['last_xi'][:,i]=np.stack([fine_increments[sub],xi]);out['last_bridge'][i]=zeta;out['last_noise_on'][:,i]=on
            if tick%sample==0:
                i=tick//sample-1
                for ri,s in enumerate(systems):out['state'][ri,i],out['ligand'][ri,i],out['production'][ri,i],out['degradation'][ri,i]=s.x,s.F,s.P,s.D
                out['block_GN'][:,i]=block/cfg['sample_interval'];block.fill(0.)
                if progress and tick%(5*sample)==0:progress(tick*h)
    out.update(hits=np.stack([s.hits for s in systems]),correction=np.stack([s.correction for s in systems]),upper_hits=np.stack([s.upper_hits for s in systems]),steps=np.array([s.steps for s in systems]),dt=np.array([h,2*h]),
        max_budget=np.array([s.max_budget for s in systems]),max_shared=np.array([s.max_shared for s in systems]),max_transport=np.zeros(2),all_physical=np.array([s.all_physical for s in systems]))
    return out

class Equations:
    """Separate scalar-cell implementation for full deterministic references."""
    def __init__(self,cfg,arm):
        if arm not in ARMS:raise ValueError('Unknown feedback arm')
        self.cfg=cfg;self.arm=arm;self.n=cfg['cells'];self.m=StateMap(cfg);self.fixed=constants(cfg)
    def evaluate(self,y):
        n=self.n;m=self.m;p=self.cfg['parameters'];x=y[:4*n].reshape(n,4);F=y[4*n:5*n];dtype=np.result_type(y,float)
        f=np.zeros(7*n+2,dtype=dtype);J=np.zeros((7*n+2,7*n+2),dtype=dtype)
        hp=lambda v,k,s:s*k**s*v**(s-1)/(k**s+v**s)**2
        for i in range(n):
            sl=slice(4*i,4*i+4);v=x[i];f[sl]=m.cell.rhs(v,F[i]);J[sl,sl]=m.cell.jacobian(v,F[i]);J[sl,4*n+i]=m.cell.signal_derivative(v,F[i])
            if self.arm=='self_activation_constant':
                dg=self.fixed[0]-p['vsg2']*hill(v[0],p['Kag2'],p['s']);dn=self.fixed[1]-p['vsn2']*hill(v[1],p['Kan'],p['v'])
                ig=1-hill(v[0],p['Kin2'],p['w']);inn=1-hill(v[1],p['Kig'],p['q'])
                f[4*i]+=dg*inn;f[4*i+1]+=dn*ig
                J[4*i,4*i]-=p['vsg2']*hp(v[0],p['Kag2'],p['s'])*inn
                J[4*i,4*i+1]-=dg*hp(v[1],p['Kig'],p['q'])
                J[4*i+1,4*i+1]-=p['vsn2']*hp(v[1],p['Kan'],p['v'])*ig
                J[4*i+1,4*i]-=dn*hp(v[0],p['Kin2'],p['w'])
        q=m.source(x[:,1]);qp=m.source_derivative(x[:,1])
        if self.arm=='source_constant':q=np.full(n,self.fixed[2],dtype=dtype);qp=np.zeros(n,dtype=dtype)
        k=m.l['kdf'];f[4*n:5*n]=q.mean()-k*F;J[4*n:5*n,np.arange(n)*4+1]=qp[None,:]/n;J[4*n:5*n,4*n:5*n]=-k*np.eye(n)
        f[5*n:7*n]=x[:,:2].ravel()
        for i in range(n):J[5*n+2*i,4*i]=1.;J[5*n+2*i+1,4*i+1]=1.
        f[-2:]=q.sum(),k*F.sum();J[-2,np.arange(n)*4+1]=qp;J[-1,4*n:5*n]=k
        return f,J

def reference(cfg,initial,pi,arm,method):
    n=cfg['cells'];eq=Equations(cfg,arm);y0=np.r_[initial['x'][pi].ravel(),initial['F'][pi],np.zeros(2*n+2)]
    times=np.r_[0.,np.arange(1,round(cfg['duration']/cfg['sample_interval'])+1)*cfg['sample_interval']]
    sol=solve_ivp(lambda t,y:eq.evaluate(y)[0],(0.,cfg['duration']),y0,method=method,t_eval=times,jac=lambda t,y:eq.evaluate(y)[1],rtol=cfg['references']['rtol'],atol=cfg['references']['atol'])
    return dict(population_id=pi,arm=arm,method=method,success=sol.success,message=sol.message,times=sol.t.tolist(),state=sol.y.T.tolist(),evaluations=sol.nfev)
