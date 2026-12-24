"""All-cell common-garden continuation through two conservative divisions.

Every cell receives the same declared receptor input, independently of its
state, source identity or ancestry. Endogenous per-cell ligand remains fully
dynamic but is disconnected from reception. This is an idealized input
override, not a physical bath or extracellular transport model.

State layout for n descendants is exactly 15n: GNRE(4n), F(n), GN
concentration-time quadratures(2n), GNR production amounts(3n), GNR loss
amounts(3n), ligand production amounts(n), ligand loss amounts(n). Stage-B
measurement origins begin at transfer and are partitioned, never reset, at
birth. Gene counters track only G/N/R; ERK is an activity fraction.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import coo_matrix

from embryo.noise_formation import ligand_production
from embryo.tristable import TristableCircuit, _hill, _hill_derivative


def validate(cfg):
    if cfg['contexts'] != ['common', 'low', 'high'] or cfg['counts'] != ['undivided', 'divided']:
        raise ValueError('Declared three common-garden inputs and two count arms required')
    if list(cfg['solvers']) != ['BDF', 'Radau']:
        raise ValueError('Both declared adaptive solvers are required')
    if set(cfg['garden_signals']) != set(cfg['contexts']):
        raise ValueError('One signal per declared input context required')
    if not (np.isfinite(list(cfg['garden_signals'].values())).all()
            and min(cfg['garden_signals'].values()) > 0
            and cfg['garden_signals']['common'] == cfg['common_signal']):
        raise ValueError('Positive finite input values and unchanged common S0 required')
    expected = [0., cfg['division_times'][0], cfg['input_restore'],
                cfg['division_times'][1], cfg['duration']]
    if cfg['segments'] != expected or not np.all(np.diff(expected) > 0):
        raise ValueError('Two births and the input restoration must have ordered separate clocks')
    f, a = np.asarray(cfg['division_fractions'], float), np.asarray(cfg['amount_fractions'], float)
    if not (f.shape == a.shape == (2,) and np.isfinite(f).all() and np.isfinite(a).all()
            and (f > 0).all() and (a > 0).all() and f.sum() == 1 and a.sum() == 1):
        raise ValueError('Positive conservative capacity and gene-amount fractions required')
    if not (np.array_equal(a, [.5, .5]) and np.array_equal(f, [.45, .55])):
        raise ValueError('The declared equal-amount asymmetric-capacity map is required')
    step, window = cfg['sample_interval'], cfg['readout_window']
    times = cfg['readout_times']
    if not (step > 0 and window > 0 and times == sorted(set(times))
            and times[0] >= window and times[-1] == cfg['duration']
            and all(np.isclose(t/step, round(t/step), rtol=0, atol=1e-10)
                    for t in [*expected, *times, window])):
        raise ValueError('Aligned finite observation clocks and windows required')
    # A reported window must lie wholly in one constant-dimension phase.
    for time in times:
        phase = int(np.searchsorted(expected[1:], time, side='left'))
        if time-window < expected[phase]-1e-12:
            raise ValueError('A G/N observation window may not cross a division or input boundary')


def slices(n):
    return dict(x=slice(0,4*n), F=slice(4*n,5*n), quad=slice(5*n,7*n),
                production=slice(7*n,10*n), degradation=slice(10*n,13*n),
                F_production=slice(13*n,14*n), F_degradation=slice(14*n,15*n))


def initialize(x, F, capacities=None):
    """Preserve all transferred states; zero only new Stage-B measurement counters."""
    x = np.asarray(x, float).copy()
    if x.ndim != 2 or x.shape[1] != 4 or not len(x) or not np.isfinite(x).all():
        raise ValueError('A nonempty finite all-cell GNRE array is required')
    n = len(x)
    F = np.broadcast_to(np.asarray(F, float), (n,)).copy()
    V = np.ones(n) if capacities is None else np.asarray(capacities, float).copy()
    if V.shape != (n,) or not np.isfinite(V).all() or (V <= 0).any():
        raise ValueError('Strictly positive finite compartment capacities required')
    if not (np.isfinite(F).all() and (F >= 0).all() and (x >= 0).all() and (x[:,3] <= 1).all()):
        raise ValueError('Physical transfer states required; initial clipping is forbidden')
    meta = dict(capacities=V, ancestor=np.arange(n, dtype=np.int64),
                path=np.full(n, '', dtype='U2'), parent_index=np.full(n,-1,dtype=np.int64),
                generation=np.zeros(n,dtype=np.int64),
                GNR_origin=V[:,None]*x[:,:3], F_origin=V*F)
    return np.r_[x.ravel(), F, np.zeros(10*n)], meta


def divide(cfg, state, meta):
    """Conserve each parent's physical amounts, inherited budgets and lineage."""
    V = np.asarray(meta['capacities']); n = len(V)
    state = np.asarray(state)
    if state.shape != (15*n,):
        raise ValueError('State and lineage dimensions disagree at division')
    f, a = np.asarray(cfg['division_fractions']), np.asarray(cfg['amount_fractions'])
    ff, aa = np.tile(f,n), np.tile(a,n)
    outmeta = dict(capacities=np.repeat(V,2)*ff,
        ancestor=np.repeat(meta['ancestor'],2),
        path=np.asarray([str(path)+str(child) for path in meta['path'] for child in range(2)],dtype='U2'),
        parent_index=np.repeat(np.arange(n,dtype=np.int64),2),
        generation=np.repeat(meta['generation'],2)+1,
        GNR_origin=np.repeat(meta['GNR_origin'],2,axis=0)*aa[:,None],
        F_origin=np.repeat(meta['F_origin'],2)*ff)
    x = np.repeat(state[:4*n].reshape(n,4),2,axis=0).copy()
    x[:,:3] *= (aa/ff)[:,None]
    F = np.repeat(state[4*n:5*n],2)
    quad = np.repeat(state[5*n:7*n].reshape(n,2),2,axis=0)
    production = np.repeat(state[7*n:10*n].reshape(n,3),2,axis=0)*aa[:,None]
    degradation = np.repeat(state[10*n:13*n].reshape(n,3),2,axis=0)*aa[:,None]
    FP = np.repeat(state[13*n:14*n],2)*ff
    FD = np.repeat(state[14*n:15*n],2)*ff
    return np.r_[x.ravel(),F,quad.ravel(),production.ravel(),degradation.ravel(),FP,FD],outmeta


def signal(cfg, context, time):
    if context not in cfg['contexts']:
        raise ValueError('Undeclared common-garden input context')
    return float(cfg['garden_signals'][context] if time < cfg['input_restore'] else cfg['common_signal'])


class Equations:
    """Vectorized same-input rates and directly assembled sparse analytic Jacobian."""
    def __init__(self, cfg, meta):
        self.cfg, self.meta = cfg, meta
        self.V = np.asarray(meta['capacities']); self.n = len(self.V)
        self.p, self.l = cfg['parameters'], cfg['ligand_parameters']
        self.cell = TristableCircuit(self.p,cfg['common_signal']);self.B=self.cell.upper_bounds
        self.size=15*self.n

    def rates(self, x, S):
        G,N,R,E=x.T;p=self.p
        P=np.stack([
            (p['vsg1']*_hill(E,p['Kag1'],p['r'])+p['vsg2']*_hill(G,p['Kag2'],p['s']))*(1-_hill(N,p['Kig'],p['q'])),
            (p['vsn1']*(1-_hill(E,p['Kin1'],p['u']))+p['vsn2']*_hill(N,p['Kan'],p['v']))*(1-_hill(G,p['Kin2'],p['w'])),
            p['vsfr2']*_hill(G,p['Kafr'],1)+p['vsfr1']*(1-_hill(N,p['Kifr'],1)),
            p['va']*R*S/(S+p['Kd'])*(1-E)/(p['Ka']+1-E)],axis=-1)
        D=np.stack([p['kdg']*G,p['kdn']*N,p['kdfr']*R,p['vin']*E/(p['Ki']+E)],axis=-1)
        return P,D

    def rhs(self, time, state, S):
        n=self.n;x=state[:4*n].reshape(n,4);F=state[4*n:5*n]
        P,D=self.rates(x,S);q=ligand_production(self.l,x[:,1])
        out=np.zeros(self.size,dtype=np.result_type(state,float))
        out[:4*n]=(P-D).ravel();out[4*n:5*n]=q-self.l['kdf']*F
        out[5*n:7*n]=x[:,:2].ravel()
        out[7*n:10*n]=(self.V[:,None]*P[:,:3]).ravel()
        out[10*n:13*n]=(self.V[:,None]*D[:,:3]).ravel()
        out[13*n:14*n]=self.V*q;out[14*n:15*n]=self.V*self.l['kdf']*F
        return out

    def jacobian(self, time, state, S):
        n,p,l=self.n,self.p,self.l;x=state[:4*n].reshape(n,4);G,N,R,E=x.T
        A=np.zeros((n,4,4))
        ag=p['vsg1']*_hill(E,p['Kag1'],p['r'])+p['vsg2']*_hill(G,p['Kag2'],p['s'])
        an=p['vsn1']*(1-_hill(E,p['Kin1'],p['u']))+p['vsn2']*_hill(N,p['Kan'],p['v'])
        ig,inn=1-_hill(G,p['Kin2'],p['w']),1-_hill(N,p['Kig'],p['q'])
        act=p['va']*S/(S+p['Kd'])
        A[:,0,0]=p['vsg2']*_hill_derivative(G,p['Kag2'],p['s'])*inn-p['kdg']
        A[:,0,1]=-ag*_hill_derivative(N,p['Kig'],p['q'])
        A[:,0,3]=p['vsg1']*_hill_derivative(E,p['Kag1'],p['r'])*inn
        A[:,1,0]=-an*_hill_derivative(G,p['Kin2'],p['w'])
        A[:,1,1]=p['vsn2']*_hill_derivative(N,p['Kan'],p['v'])*ig-p['kdn']
        A[:,1,3]=-p['vsn1']*_hill_derivative(E,p['Kin1'],p['u'])*ig
        A[:,2,0]=p['vsfr2']*_hill_derivative(G,p['Kafr'],1)
        A[:,2,1]=-p['vsfr1']*_hill_derivative(N,p['Kifr'],1);A[:,2,2]=-p['kdfr']
        A[:,3,2]=act*(1-E)/(p['Ka']+1-E)
        A[:,3,3]=-act*R*p['Ka']/(p['Ka']+1-E)**2-p['vin']*p['Ki']/(p['Ki']+E)**2
        ii,aa,bb=np.indices(A.shape);rows=[(4*ii+aa).ravel()];cols=[(4*ii+bb).ravel()];data=[A.ravel()]
        def add(r,c,v):
            rows.append(np.asarray(r).ravel());cols.append(np.asarray(c).ravel());data.append(np.asarray(v).ravel())
        qp=l['vsf']*_hill_derivative(N,l['Kaf'],l['z']);indices=np.arange(n)
        add(4*n+indices,4*indices+1,qp)
        add(4*n+indices,4*n+indices,np.full(n,-l['kdf']))
        add(5*n+np.arange(2*n),4*np.repeat(indices,2)+np.tile([0,1],n),np.ones(2*n))
        production=A[:,:3,:].copy()
        for gene,key in enumerate(['kdg','kdn','kdfr']):
            production[:,gene,gene]+=p[key]
        ii,aa,bb=np.indices(production.shape)
        add(7*n+3*ii+aa,4*ii+bb,self.V[ii]*production[ii,aa,bb])
        for gene,key in enumerate(['kdg','kdn','kdfr']):
            add(10*n+3*indices+gene,4*indices+gene,self.V*p[key])
        add(13*n+indices,4*indices+1,self.V*qp)
        add(14*n+indices,4*n+indices,self.V*l['kdf'])
        J=coo_matrix((np.concatenate(data),(np.concatenate(rows),np.concatenate(cols))),shape=(self.size,self.size)).tocsc()
        J.eliminate_zeros();return J


def physical_scales(eq):
    return np.r_[np.tile(eq.B,eq.n),np.full(eq.n,eq.cfg['common_signal'])]


def invariant_bounds(eq, initial_state):
    x=initial_state[:4*eq.n].reshape(eq.n,4)
    upper=np.maximum(x,eq.B[None,:]);upper[:,3]=1
    ligand_upper=np.maximum(initial_state[4*eq.n:5*eq.n],
        ligand_production(eq.l,upper[:,1])/eq.l['kdf'])
    return np.r_[upper.ravel(),ligand_upper]


def solve_case(cfg, initial, ci, pi, context, count, solver):
    """Follow every source cell, preserving both source conditions externally.

    Four phase arrays retain both sides of births and the input restoration.
    Phase endpoints use that phase's constant input; therefore the readout at
    100 is the held-input endpoint, before receptor input is restored. State
    continuity and the post-restoration input are both saved explicitly.
    """
    validate(cfg)
    if count not in cfg['counts'] or solver not in cfg['solvers']:
        raise ValueError('Undeclared count arm or numerical solver')
    x=np.asarray(initial['x'][ci,pi]);F=np.asarray(initial['F'][ci,pi])
    y,meta=initialize(x,F,initial.get('capacities'))
    if len(x)!=cfg['cells']:
        raise ValueError('All declared source ancestors must enter the garden')
    out=dict(source_GNRE=x.copy(),source_F=np.broadcast_to(F,(len(x),)).copy(),
             source_capacities=meta['capacities'].copy(),readout_times=np.asarray(cfg['readout_times']))
    parts=[];diagnostics=[]
    for phase,(start,end) in enumerate(zip(cfg['segments'][:-1],cfg['segments'][1:])):
        if phase:
            before_y=y.copy();before_meta={key:np.asarray(value).copy() for key,value in meta.items()}
            birth=count=='divided' and start in cfg['division_times']
            if birth:y,meta=divide(cfg,y,meta)
            else:y=y.copy();meta={key:np.asarray(value).copy() for key,value in meta.items()}
            boundary=phase-1
            out.update({f'boundary{boundary}_time':np.array(start),
                f'boundary{boundary}_state_before':before_y,f'boundary{boundary}_state_after':y.copy(),
                f'boundary{boundary}_kind':np.array('division' if birth else 'input_restore' if start==cfg['input_restore'] else 'identity'),
                f'boundary{boundary}_signal_before':np.full(len(before_meta['capacities']),signal(cfg,context,(cfg['segments'][phase-1]+start)/2)),
                f'boundary{boundary}_signal_after':np.full(len(meta['capacities']),signal(cfg,context,(start+end)/2))})
            for key,value in before_meta.items():out[f'boundary{boundary}_{key}_before']=value
            for key,value in meta.items():out[f'boundary{boundary}_{key}_after']=np.asarray(value).copy()
        eq=Equations(cfg,meta);S=signal(cfg,context,(start+end)/2);v=cfg['solvers'][solver]
        initial_y=y.copy()
        sol=solve_ivp(lambda t,z:eq.rhs(t,z,S),(start,end),initial_y,
            method=v['method'],jac=lambda t,z:eq.jacobian(t,z,S),rtol=v['rtol'],atol=v['atol'],dense_output=True)
        if not sol.success or sol.t[-1]!=end:
            raise RuntimeError(f'{ci}/{pi}/{context}/{count}/{solver}/phase{phase}: {sol.message}')
        times=np.arange(round(start/cfg['sample_interval']),round(end/cfg['sample_interval'])+1)*cfg['sample_interval']
        values=sol.sol(times).T;values[0]=initial_y;values[-1]=sol.y[:,-1]
        prefix=f'phase{phase}_'
        out.update({prefix+'times':times,prefix+'state':values,
            prefix+'internal_times':sol.t,prefix+'internal_state':sol.y.T,
            prefix+'rhs':np.stack([eq.rhs(t,z,S) for t,z in zip(times,values)]),
            prefix+'signal':np.full((len(times),eq.n),S),
            prefix+'initial':initial_y,prefix+'physical_upper':invariant_bounds(eq,initial_y)})
        for key,value in meta.items():out[prefix+key]=np.asarray(value).copy()
        parts.append((times,values,{key:np.asarray(value).copy() for key,value in meta.items()},S))
        diagnostics.append(dict(phase=phase,success=bool(sol.success),reached_end=bool(sol.t[-1]==end),
            cells=eq.n,nfev=int(sol.nfev),njev=int(sol.njev),nlu=int(sol.nlu)))
        y=sol.y[:,-1].copy()
    for wi,time in enumerate(cfg['readout_times']):
        phase=int(np.searchsorted(cfg['segments'][1:],time,side='left'))
        times,values,meta,S=parts[phase];n=len(meta['capacities'])
        hi=round((time-times[0])/cfg['sample_interval'])
        lo=round((time-cfg['readout_window']-times[0])/cfg['sample_interval'])
        GN=((values[hi,5*n:7*n]-values[lo,5*n:7*n])/cfg['readout_window']).reshape(n,2)
        out.update({f'w{wi}_time':np.array(time),f'w{wi}_phase_index':np.array(phase),
            f'w{wi}_GN':GN,f'w{wi}_GNRE':values[hi,:4*n].reshape(n,4).copy(),
            f'w{wi}_F':values[hi,4*n:5*n].copy(),f'w{wi}_state':values[hi].copy(),
            f'w{wi}_signal':np.full(n,S)})
        for key,value in meta.items():out[f'w{wi}_{key}']=np.asarray(value).copy()
    return out,dict(segments=diagnostics)
