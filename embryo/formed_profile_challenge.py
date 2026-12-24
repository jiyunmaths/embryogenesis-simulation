"""Fixed-kinetics instruction and withdrawal with a finite endogenous ligand.

Uniform receptor instructions do not overwrite cell activities or ligand mass.
Responses are population-coupled; no autonomous-identity claim follows.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp

from embryo.identity_state_map import StateMap
from embryo.noise_formation import activity_bands
from embryo.progenitor_formation import production_bounds


def validate(cfg):
    if cfg['arms']!=['sham','low_withdraw','high_withdraw','low_hold','high_hold'] or list(cfg['solvers'])!=['BDF','Radau']:
        raise ValueError('The declared five arms and two solver order are required')
    dt=cfg['sample_interval'];end=cfg['duration'];pulse=cfg['pulse_end'];window=cfg['readout_window'];marks=cfg['readout_times']
    clocks=[end,pulse,window,*marks]
    if not(dt>0 and 0<pulse<end and window>0 and len(marks)==3 and marks==sorted(set(marks)) and marks[0]==pulse and marks[-1]==end and all(window<=t<=end for t in marks)):
        raise ValueError('Invalid pulse, duration or readout clocks')
    if any(not np.isclose(t/dt,round(t/dt),rtol=0,atol=1e-10) for t in clocks):
        raise ValueError('Every clock must align with the observation interval')
    if not(0<cfg['low_gain']<1 and cfg['high_offset']>0):raise ValueError('Invalid instructions')


def extract_initial(cfg, parent):
    s=cfg['source'];ix=(s['timestep_index'],s['sample_index'],s['amplitude_index'],s['noise_index'],s['context_index'])
    wi=(s['timestep_index'],s['readout_index'],s['amplitude_index'],s['noise_index'],s['context_index'])
    return dict(x=parent['state'][ix].copy(),F=parent['ligand'][ix].copy(),
        production=parent['production'][ix].copy(),degradation=parent['degradation'][ix].copy(),
        initial_total=np.full(cfg['populations'],cfg['cells']*cfg['initial_ligand']),
        donor_GN=parent['window_GN'][wi].copy(),ids=parent['ids'].copy())


def reception(cfg, arm, time, first_segment=False):
    if arm not in cfg['arms']:raise ValueError('Unknown arm '+arm)
    active=arm.endswith('_hold') or (arm.endswith('_withdraw') and (time<cfg['pulse_end'] or first_segment))
    if active and arm.startswith('low'):return cfg['low_gain'],0.
    if active and arm.startswith('high'):return 1.,cfg['high_offset']
    return 1.,0.


class Equations:
    """Full shared-pool state plus continuous marker and amount quadratures."""
    def __init__(self,cfg):
        self.cfg=cfg;self.model=StateMap(cfg);self.n=cfg['cells']

    def evaluate(self,y,gain,offset):
        n=self.n;m=self.model;x=y[:4*n].reshape(n,4);F=y[4*n:5*n]
        f=np.zeros(7*n+2);J=np.zeros((7*n+2,7*n+2));S=gain*F+offset
        for i in range(n):
            sl=slice(4*i,4*i+4)
            f[sl]=m.cell.rhs(x[i],S[i]);J[sl,sl]=m.cell.jacobian(x[i],S[i])
            J[sl,4*n+i]=gain*m.cell.signal_derivative(x[i],S[i])
        q=m.source(x[:,1]);qp=m.source_derivative(x[:,1]);k=m.l['kdf']
        f[4*n:5*n]=q.mean()-k*F
        J[4*n:5*n,np.arange(n)*4+1]=qp[None,:]/n
        J[4*n:5*n,4*n:5*n]=-k*np.eye(n)
        f[5*n:7*n]=x[:,:2].ravel()
        for i in range(n):J[5*n+2*i,4*i]=1.;J[5*n+2*i+1,4*i+1]=1.
        f[-2:]=q.sum(),k*F.sum()
        J[-2,np.arange(n)*4+1]=qp;J[-1,4*n:5*n]=k
        return f,J


def solve_case(cfg,initial,pi,arm,solver):
    validate(cfg);n=cfg['cells'];eq=Equations(cfg);v=cfg['solvers'][solver]
    y0=np.r_[initial['x'][pi].ravel(),initial['F'][pi],np.zeros(2*n),initial['production'][pi],initial['degradation'][pi]]
    samples=[];internal=[];counts=[];solutions=[]
    for phase,(start,end) in enumerate([(0.,cfg['pulse_end']),(cfg['pulse_end'],cfg['duration'])]):
        gain,offset=reception(cfg,arm,start,first_segment=phase==0)
        sol=solve_ivp(lambda t,y:eq.evaluate(y,gain,offset)[0],(start,end),y0,method=v['method'],
            jac=lambda t,y:eq.evaluate(y,gain,offset)[1],rtol=v['rtol'],atol=v['atol'],dense_output=True)
        if not sol.success:
            raise RuntimeError(f'{pi}/{arm}/{solver} phase{phase}: {sol.message}')
        times=np.arange(round(start/cfg['sample_interval']),round(end/cfg['sample_interval'])+1)*cfg['sample_interval']
        values=sol.sol(times).T;values[0]=y0;values[-1]=sol.y[:,-1]
        if phase:times=times[1:];values=values[1:]
        samples.append((times,values))
        internal.append((sol.t[1:] if phase else sol.t,sol.y.T[1:] if phase else sol.y.T))
        counts.append(dict(nfev=sol.nfev,njev=sol.njev,nlu=sol.nlu))
        solutions.append(sol);y0=sol.y[:,-1].copy()
    times=np.concatenate([t for t,y in samples]);state=np.concatenate([y for t,y in samples])
    it=np.concatenate([t for t,y in internal]);iy=np.concatenate([y for t,y in internal])
    signal=np.empty((len(times),n));rhs=np.empty_like(state)
    for i,t in enumerate(times):
        gain,offset=reception(cfg,arm,t)
        signal[i]=gain*state[i,4*n:5*n]+offset;rhs[i]=eq.evaluate(state[i],gain,offset)[0]
    windows=[]
    for t in cfg['readout_times']:
        hi=round(t/cfg['sample_interval']);lo=round((t-cfg['readout_window'])/cfg['sample_interval'])
        windows.append(((state[hi,5*n:7*n]-state[lo,5*n:7*n])/cfg['readout_window']).reshape(n,2))
    return dict(times=times,state=state,internal_times=it,internal_state=iy,
        window_GN=np.array(windows),signal=signal,rhs=rhs,initial=state[0].copy(),
        boundary_before=solutions[0].y[:,-1],boundary_after=solutions[1].y[:,0]),counts


def readouts(cfg,initial,cache):
    B=production_bounds(cfg['parameters']);R=len(cfg['solvers']);T=len(cfg['readout_times']);A=len(cfg['arms']);P=cfg['populations'];n=cfg['cells']
    GN=np.empty((R,T,A,P,n,2));raw=np.empty((R,T,A,P,n,4))
    ids=[round(t/cfg['sample_interval']) for t in cfg['readout_times']]
    for ri,solver in enumerate(cfg['solvers']):
        for ai,arm in enumerate(cfg['arms']):
            for pi in range(P):
                d=cache[(pi,arm,solver)];GN[ri,:,ai,pi]=d['window_GN']/B[:2]
                raw[ri,:,ai,pi]=d['state'][ids,:4*n].reshape(T,n,4)/B
    source=activity_bands(initial['donor_GN'][...,0],initial['donor_GN'][...,1],B[:2])
    codes=activity_bands(GN[...,0],GN[...,1],[1.,1.]);counts=np.stack([(codes==k).sum(-1) for k in range(4)],-1)
    delta=GN-GN[:,:,0:1];cell_rms=np.sqrt(np.mean(delta**2,-1))
    withdraw=[cfg['arms'].index(d+'_withdraw') for d in ['low','high']]
    hold=[cfg['arms'].index(d+'_hold') for d in ['low','high']]
    signs=np.array([[-1.,1.],[1.,-1.]])[None,None,:,None,None,:]
    directed=delta[:,:,withdraw]*signs;held_directed=delta[:,:,hold]*signs
    targets=np.stack([source==1,source==0]);opposite=np.array([0,1])[None,:,None,None]
    effective=targets[None]&(codes[:,0,withdraw]==opposite)&(directed[:,0]>.1).all(-1)
    held_effective=targets[None]&(codes[:,0,hold]==opposite)&(held_directed[:,0]>.1).all(-1)
    # Time comes before direction; reduce time only, leaving R,D,P,n.
    recovered=effective&(codes[:,1:,withdraw]==source[None,None,None]).all(1)&(cell_rms[:,1:,withdraw]<=.05).all(1)
    persisted=effective&(codes[:,1:,withdraw]==opposite[:,None]).all(1)
    held_sustained=targets[None]&(codes[:,:,hold]==opposite[:,None]).all(1)&(held_directed>.1).all((-1,1))
    out=dict(source_codes=source,GN=GN,codes=codes,counts=counts,directed=directed,held_directed=held_directed,
        effective=effective,held_effective=held_effective,held_sustained=held_sustained,recovered=recovered,
        persisted=persisted,unresolved=effective&~recovered&~persisted,ineffective=targets[None]&~effective,
        targets=targets,target_counts=targets.sum(-1).T,cell_rms_vs_sham=cell_rms,
        population_rms_vs_sham=np.sqrt(np.mean(delta**2,(-2,-1))),mean_delta_vs_sham=delta.mean(-2),
        raw_full_rms_vs_sham=np.sqrt(np.mean((raw-raw[:,:,0:1])**2,(-2,-1))),
        cell_rms_vs_held=np.sqrt(np.mean((GN[:,:,withdraw]-GN[:,:,hold])**2,-1)),
        cell_rms_from_source=np.sqrt(np.mean((GN-initial['donor_GN']/B[:2])**2,-1)))
    return {k:v.tolist() for k,v in out.items()}


def response_rows(cfg,readout):
    rows=[];targets=np.array(readout['targets']);counts=targets.sum(-1)
    for ri,solver in enumerate(cfg['solvers']):
        for di,direction in enumerate(['low','high']):
            eligible=counts[di]>0;per=[]
            for pi in range(cfg['populations']):
                row=dict(population_id=pi,target_count=int(counts[di,pi]))
                for k in ['effective','recovered','persisted','unresolved','ineffective','held_effective','held_sustained']:
                    row[k]=int(np.array(readout[k])[ri,di,pi].sum())
                per.append(row)
            rows.append(dict(solver=solver,direction=direction,eligible_ids=np.flatnonzero(eligible).tolist(),
                target_cells=int(counts[di].sum()),preparations=per,
                totals={k:sum(p[k] for p in per) for k in ['effective','recovered','persisted','unresolved','ineffective','held_effective','held_sustained']}))
    return rows
