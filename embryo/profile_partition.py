"""One conservative partition of mature profiles coupled to a finite shared pool."""
from __future__ import annotations
import numpy as np
from scipy.integrate import solve_ivp
from embryo.noise_formation import cell_terms,ligand_production
from embryo.progenitor_formation import production_bounds
from embryo.tristable import TristableCircuit

ARMS=['undivided','copied','partitioned']

def extract_initial(cfg,parent,parent_initial):
    s=cfg['source'];ix=(s['timestep_index'],s['sample_index'],s['amplitude_index'],s['noise_index'],s['context_index'])
    wi=(s['timestep_index'],s['readout_index'],s['amplitude_index'],s['noise_index'],s['context_index'])
    F=parent['ligand'][ix].copy()
    return dict(x=parent['state'][ix].copy(),F=F,Q=F.sum(-1),production=parent['production'][ix].copy(),degradation=parent['degradation'][ix].copy(),
        initial_total=parent_initial['F'][s['amplitude_index']].sum(-1),donor_GN=parent['window_GN'][wi].copy(),ids=parent['ids'].copy())

def prepare(cfg,initial,pi,arm):
    if arm not in ARMS:raise ValueError('Unknown partition arm')
    x=initial['x'][pi].copy();N=len(x)
    if x.shape!=(cfg['cells'],4):raise ValueError('Source shape')
    f=np.asarray(cfg['daughter_capacities'],float);p=np.asarray(cfg['intracellular_amount_fractions'],float)
    if f.shape!=(2,) or p.shape!=(2,) or not(np.isfinite(f).all() and np.isfinite(p).all() and(f>0).all() and(p>0).all()) or abs(f.sum()-1)>1e-15 or abs(p.sum()-1)>1e-15:raise ValueError('Conservative positive fractions required')
    if arm=='undivided':capacities=np.ones(N);family=np.arange(N)
    else:
        x=np.repeat(x,2,axis=0);capacities=np.tile(f,N);family=np.repeat(np.arange(N),2)
        if arm=='partitioned':x[:,:3]*=np.tile(p/f,N)[:,None]
    n=len(x);y=np.r_[x.ravel(),initial['Q'][pi],np.zeros(2*n),initial['production'][pi],initial['degradation'][pi]]
    return dict(state=y,capacities=capacities,family=family)

class Equations:
    """State=(GNRE4n,Qtotal,GNquadratures2n,cumulativeP,D)."""
    def __init__(self,cfg,capacities):
        self.cfg=cfg;self.c=np.asarray(capacities,float)
        if self.c.ndim!=1 or not(np.isfinite(self.c).all() and(self.c>0).all()):raise ValueError('Positive capacities required')
        self.n=len(self.c);self.total=self.c.sum();self.cell=TristableCircuit(cfg['parameters'],1.);self.l=cfg['ligand_parameters']
    def evaluate(self,y,jacobian=True):
        n=self.n;x=y[:4*n].reshape(n,4);Q=y[4*n];F=Q/self.total;dtype=np.result_type(y,float)
        f=np.zeros(6*n+3,dtype=dtype);J=np.zeros((6*n+3,6*n+3),dtype=dtype) if jacobian else None
        pg,dg,pn,dn,pr,dr,de=cell_terms(self.cfg['parameters'],*np.moveaxis(x,-1,0),F)
        f[:4*n]=np.stack([pg-dg,pn-dn,pr-dr,de],-1).ravel()
        if jacobian:
            for i in range(n):
                sl=slice(4*i,4*i+4);J[sl,sl]=self.cell.jacobian(x[i],F);J[sl,4*n]=self.cell.signal_derivative(x[i],F)/self.total
        q=ligand_production(self.l,x[:,1]);l=self.l
        source=np.sum(self.c*q);loss=l['kdf']*Q
        f[4*n]=source-loss
        f[4*n+1:6*n+1]=x[:,:2].ravel();f[-2:]=source,loss
        if jacobian:
            slope=l['vsf']*l['z']*l['Kaf']**l['z']*x[:,1]**(l['z']-1)/(l['Kaf']**l['z']+x[:,1]**l['z'])**2
            J[4*n,np.arange(n)*4+1]=self.c*slope;J[4*n,4*n]=-l['kdf']
            for i in range(n):J[4*n+1+2*i,4*i]=1.;J[4*n+2+2*i,4*i+1]=1.
            J[-2,np.arange(n)*4+1]=self.c*slope;J[-1,4*n]=l['kdf']
        return f,J

def family_average(values,capacities,family):
    values=np.asarray(values);return np.stack([np.average(values[...,family==i,:],axis=-2,weights=capacities[family==i]) for i in range(int(family.max())+1)],axis=-2)

def solve_case(cfg,initial,pi,arm,method):
    prepared=prepare(cfg,initial,pi,arm);eq=Equations(cfg,prepared['capacities']);n=eq.n;y0=prepared['state'];v=cfg['solvers']
    sol=solve_ivp(lambda t,y:eq.evaluate(y,False)[0],(0.,cfg['duration']),y0,method=method,jac=lambda t,y:eq.evaluate(y)[1],rtol=v['rtol'],atol=v['atol'],max_step=v['max_step'],dense_output=True)
    if not sol.success or sol.t[-1]!=cfg['duration']:raise RuntimeError(f'{pi}/{arm}/{method}: {sol.message}')
    times=np.arange(round(cfg['duration']/cfg['sample_interval'])+1)*cfg['sample_interval'];state=sol.sol(times).T;state[0]=y0;state[-1]=sol.y[:,-1]
    windows=[]
    for t in cfg['readout_times']:
        end=round(t/cfg['sample_interval']);start=round((t-cfg['readout_window'])/cfg['sample_interval'])
        windows.append(((state[end,4*n+1:6*n+1]-state[start,4*n+1:6*n+1])/cfg['readout_window']).reshape(n,2))
    data=dict(times=times,state=state,internal_times=sol.t,internal_state=sol.y.T,window_GN=np.asarray(windows),rhs=np.stack([eq.evaluate(y,False)[0] for y in state]),signal=state[:,4*n]/eq.total,initial_y=y0,capacities=prepared['capacities'],family=prepared['family'])
    return data,dict(population_id=pi,arm=arm,method=method,nfev=sol.nfev,njev=sol.njev,nlu=sol.nlu,internal_states=len(sol.t))
