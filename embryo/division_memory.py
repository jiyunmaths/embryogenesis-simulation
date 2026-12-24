"""Conditional regulatory memory through one conservative prescribed division.

Cell profiles never select kinetics.  Ancestral G/N tags select only the
registered weak reception intervention and the measurements to follow.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import coo_matrix

from embryo.growing_local_transport import ring_geometry, conservative_flow
from embryo.noise_formation import activity_bands, ligand_production
from embryo.tristable import TristableCircuit, _hill, _hill_derivative


def clean(value):
    if isinstance(value, np.ndarray):
        return clean(value.tolist())
    if isinstance(value, np.generic):
        return clean(value.item())
    if isinstance(value, dict):
        return {key: clean(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean(item) for item in value]
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def validate(cfg):
    if (cfg['contexts'] != ['common', 'local'] or
            cfg['counts'] != ['undivided', 'divided'] or
            cfg['interventions'] != ['sham', 'pulse'] or
            list(cfg['solvers']) != ['BDF', 'Radau']):
        raise ValueError('The declared eight-arm cube and two solvers are required')
    expected = [0., cfg['division_time'], cfg['pulse']['start'],
                cfg['pulse']['end'], cfg['duration']]
    if cfg['segments'] != expected or not np.all(np.diff(expected) > 0):
        raise ValueError('The division and pulse clocks must be distinct and ordered')
    ticks = [*expected, *cfg['readout_times'], cfg['readout_window']]
    step = cfg['sample_interval']
    if not (step > 0 and cfg['readout_window'] > 0 and
            cfg['readout_times'] == sorted(set(cfg['readout_times'])) and
            cfg['readout_times'][0] >= cfg['division_time'] + cfg['readout_window'] and
            cfg['readout_times'][-1] == cfg['duration'] and
            all(np.isclose(t / step, round(t / step), rtol=0, atol=1e-10) for t in ticks)):
        raise ValueError('Observation clocks must align and stay after the division')
    f = np.asarray(cfg['division_fractions'], float)
    a = np.asarray([.5, .5], float)
    if not (f.shape == a.shape == (2,) and (f > 0).all() and (a > 0).all()
            and f.sum() == 1. and a.sum() == 1.):
        raise ValueError('Positive conservative daughter fractions required')
    if not (cfg['common_signal'] > 0 and
            0 < cfg['pulse']['G_gain'] < 1 < cfg['pulse']['N_gain']):
        raise ValueError('Declared positive adverse receptor gains required')


def extract_initial(cfg, source, certificates):
    """Copy all source cells and the original targets, without a wash or reselection."""
    initial = {name: np.asarray(source[name]).copy() for name in
               ['x', 'F', 'production', 'degradation', 'initial_total', 'ids',
                'capacities', 'source_dt', 'source_codes', 'targets', 'donor_GN']}
    P, n = cfg['populations'], cfg['cells']
    if (initial['x'].shape != (2, P, n, 4) or initial['F'].shape != (2, P, n)
            or initial['targets'].shape != (2, P) or (initial['targets'] < 0).any()
            or (initial['targets'] >= n).any()):
        raise ValueError('Both raw source clocks and original eligible targets required')
    for key, values in certificates.items():
        initial['reference_' + key] = np.asarray(values).copy()
    return initial


def metadata(cfg, initial, pi, count, after=False):
    V = initial['capacities'].copy(); family = np.arange(len(V))
    indices = initial['targets'][:, pi].copy(); profiles = np.arange(2)
    if after and count == 'divided':
        V = np.repeat(V, 2) * np.tile(cfg['division_fractions'], len(V))
        family = np.repeat(family, 2)
        indices = (2 * indices[:, None] + np.arange(2)).ravel()
        profiles = np.repeat(profiles, 2)
    return dict(capacities=V, family=family, target_indices=indices,
                target_profiles=profiles, target_families=family[indices])


def initial_state(cfg, initial, ci, pi):
    n = cfg['cells']; x = initial['x'][ci, pi]
    return np.r_[x.ravel(), initial['F'][ci, pi], np.zeros(2 * n + 16),
                 initial['production'][ci, pi], initial['degradation'][ci, pi]]


def event_map(cfg, y, before, after, count):
    """Reset only target gene counters in both arms; conserve physical amounts."""
    n = len(before['capacities']); m = len(before['target_indices'])
    x = y[:4*n].reshape(n, 4); F = y[4*n:5*n]; Q = y[5*n:7*n].reshape(n, 2)
    if count == 'divided':
        x = np.repeat(x, 2, axis=0).copy()
        x[:, :3] *= np.tile(.5 / np.asarray(cfg['division_fractions']), n)[:, None]
        F = np.repeat(F, 2); Q = np.repeat(Q, 2, axis=0)
    elif count != 'undivided':
        raise ValueError('Unknown count trajectory')
    else:
        x, F, Q = x.copy(), F.copy(), Q.copy()
    nt = len(after['target_indices'])
    assert len(y) == 7*n + 8*m + 2
    return np.r_[x.ravel(), F, Q.ravel(), np.zeros(8*nt), y[-2:]]


class Equations:
    """State: GNRE4n,F_n,GNquadratures2n,targetP4m,targetD4m,totalPF,DF.

    The RHS is vectorized and never constructs a Jacobian.  The analytic
    Jacobian is assembled directly as sparse COO entries, including counters.
    """
    def __init__(self, cfg, context, meta):
        self.cfg, self.context = cfg, context
        self.V = np.asarray(meta['capacities']); self.n = len(self.V)
        self.targets = np.asarray(meta['target_indices'], int)
        self.profiles = np.asarray(meta['target_profiles'], int); self.m = len(self.targets)
        self.p, self.l = cfg['parameters'], cfg['ligand_parameters']
        self.cell = TristableCircuit(self.p, cfg['common_signal']); self.B = self.cell.upper_bounds
        self.geometry = ring_geometry(self.V, cfg['diffusivity'])
        self.size = 7*self.n + 8*self.m + 2
        self.Pslice = slice(7*self.n, 7*self.n + 4*self.m)
        self.Dslice = slice(7*self.n + 4*self.m, 7*self.n + 8*self.m)
        self.L = coo_matrix(self.geometry['laplacian'])

    def reception(self, y, time, arm):
        n = self.n
        S = np.full(n, self.cfg['common_signal']) if self.context == 'common' else y[4*n:5*n].copy()
        gain = np.ones(n)
        if arm == 'pulse' and self.cfg['pulse']['start'] <= time < self.cfg['pulse']['end']:
            gain[self.targets] = np.where(self.profiles == 0,
                self.cfg['pulse']['G_gain'], self.cfg['pulse']['N_gain'])
        elif arm not in ['sham', 'pulse']:
            raise ValueError('Unknown intervention')
        return gain*S, gain

    def rates(self, x, S):
        G, N, R, E = x.T; p = self.p
        P = np.stack([
            (p['vsg1']*_hill(E,p['Kag1'],p['r']) + p['vsg2']*_hill(G,p['Kag2'],p['s']))*(1-_hill(N,p['Kig'],p['q'])),
            (p['vsn1']*(1-_hill(E,p['Kin1'],p['u'])) + p['vsn2']*_hill(N,p['Kan'],p['v']))*(1-_hill(G,p['Kin2'],p['w'])),
            p['vsfr2']*_hill(G,p['Kafr'],1) + p['vsfr1']*(1-_hill(N,p['Kifr'],1)),
            p['va']*R*S/(S+p['Kd'])*(1-E)/(p['Ka']+1-E)], axis=-1)
        D = np.stack([p['kdg']*G, p['kdn']*N, p['kdfr']*R,
                      p['vin']*E/(p['Ki']+E)], axis=-1)
        return P, D

    def rhs(self, time, y, arm):
        n = self.n; x = y[:4*n].reshape(n,4); F = y[4*n:5*n]
        S, _ = self.reception(y,time,arm); P,D = self.rates(x,S)
        q = ligand_production(self.l,x[:,1]); out = np.zeros(self.size, dtype=np.result_type(y,float))
        out[:4*n] = (P-D).ravel()
        out[4*n:5*n] = q-self.l['kdf']*F+conservative_flow(F,self.V,self.geometry['edge_conductances'])
        out[5*n:7*n] = x[:,:2].ravel()
        out[self.Pslice] = (self.V[self.targets,None]*P[self.targets]).ravel()
        out[self.Dslice] = (self.V[self.targets,None]*D[self.targets]).ravel()
        out[-2:] = self.V@q, self.l['kdf']*(self.V@F)
        return out

    def jacobian(self, time, y, arm):
        n,m,p,l = self.n,self.m,self.p,self.l
        x = y[:4*n].reshape(n,4); G,N,R,E = x.T
        S,gain = self.reception(y,time,arm)
        A = np.zeros((n,4,4)); D = np.zeros_like(A)
        ag = p['vsg1']*_hill(E,p['Kag1'],p['r'])+p['vsg2']*_hill(G,p['Kag2'],p['s'])
        an = p['vsn1']*(1-_hill(E,p['Kin1'],p['u']))+p['vsn2']*_hill(N,p['Kan'],p['v'])
        ig,inn = 1-_hill(G,p['Kin2'],p['w']),1-_hill(N,p['Kig'],p['q'])
        act = p['va']*S/(S+p['Kd'])
        A[:,0,0]=p['vsg2']*_hill_derivative(G,p['Kag2'],p['s'])*inn-p['kdg']
        A[:,0,1]=-ag*_hill_derivative(N,p['Kig'],p['q'])
        A[:,0,3]=p['vsg1']*_hill_derivative(E,p['Kag1'],p['r'])*inn
        A[:,1,0]=-an*_hill_derivative(G,p['Kin2'],p['w'])
        A[:,1,1]=p['vsn2']*_hill_derivative(N,p['Kan'],p['v'])*ig-p['kdn']
        A[:,1,3]=-p['vsn1']*_hill_derivative(E,p['Kin1'],p['u'])*ig
        A[:,2,0]=p['vsfr2']*_hill_derivative(G,p['Kafr'],1)
        A[:,2,1]=-p['vsfr1']*_hill_derivative(N,p['Kifr'],1); A[:,2,2]=-p['kdfr']
        A[:,3,2]=act*(1-E)/(p['Ka']+1-E)
        A[:,3,3]=-act*R*p['Ka']/(p['Ka']+1-E)**2-p['vin']*p['Ki']/(p['Ki']+E)**2
        D[:,0,0]=p['kdg'];D[:,1,1]=p['kdn'];D[:,2,2]=p['kdfr']
        D[:,3,3]=p['vin']*p['Ki']/(p['Ki']+E)**2
        ii,aa,bb=np.indices(A.shape)
        rows=[(4*ii+aa).ravel()];cols=[(4*ii+bb).ravel()];data=[A.ravel()]
        def add(r,c,v):
            rows.append(np.asarray(r).ravel());cols.append(np.asarray(c).ravel());data.append(np.asarray(v).ravel())
        add(4*n+self.L.row,4*n+self.L.col,self.L.data)
        qp=l['vsf']*_hill_derivative(N,l['Kaf'],l['z'])
        add(4*n+np.arange(n),4*np.arange(n)+1,qp)
        add(4*n+np.arange(n),4*n+np.arange(n),np.full(n,-l['kdf']))
        add(5*n+np.arange(2*n),4*np.repeat(np.arange(n),2)+np.tile([0,1],n),np.ones(2*n))
        ti,aa,bb=np.indices((m,4,4));tc=self.targets
        add(7*n+4*ti+aa,4*tc[ti]+bb,self.V[tc[ti]]*(A+D)[tc[ti],aa,bb])
        add(7*n+4*m+4*ti+aa,4*tc[ti]+bb,self.V[tc[ti]]*D[tc[ti],aa,bb])
        if self.context=='local':
            ds=p['va']*R*p['Kd']/(S+p['Kd'])**2*(1-E)/(p['Ka']+1-E)*gain
            add(4*np.arange(n)+3,4*n+np.arange(n),ds)
            add(7*n+4*np.arange(m)+3,4*n+tc,self.V[tc]*ds[tc])
        add(np.full(n,self.size-2),4*np.arange(n)+1,self.V*qp)
        add(np.full(n,self.size-1),4*n+np.arange(n),self.V*l['kdf'])
        J=coo_matrix((np.concatenate(data),(np.concatenate(rows),np.concatenate(cols))),shape=(self.size,self.size)).tocsc()
        J.eliminate_zeros();return J


def physical_scales(eq):
    return np.r_[np.tile(eq.B,eq.n),np.full(eq.n,eq.cfg['common_signal'])]


def invariant_bounds(eq, initial_y):
    x=initial_y[:4*eq.n].reshape(eq.n,4)
    upper=np.maximum(x,eq.B[None,:]);upper[:,3]=1.
    Fmax=max(float(initial_y[4*eq.n:5*eq.n].max()),
             float(ligand_production(eq.l,upper[:,1].max())/eq.l['kdf']))
    return np.r_[upper.ravel(),np.full(eq.n,Fmax)]


def solve_case(cfg, initial, ci, pi, context, count, arm, solver):
    validate(cfg);v=cfg['solvers'][solver]
    meta0=metadata(cfg,initial,pi,count);eq0=Equations(cfg,context,meta0)
    meta1=metadata(cfg,initial,pi,count,True);eq1=Equations(cfg,context,meta1)
    y0=initial_state(cfg,initial,ci,pi); before=None;parts=[];diagnostics=[]
    for phase,(start,end) in enumerate(zip(cfg['segments'][:-1],cfg['segments'][1:])):
        eq=eq0 if phase==0 else eq1
        if phase==1:
            before=y0.copy();y0=event_map(cfg,y0,meta0,meta1,count);after=y0.copy()
        # Freeze the phase reception schedule; boundary RHS is recorded separately.
        clock=(start+end)/2
        sol=solve_ivp(lambda t,y:eq.rhs(clock,y,arm),(start,end),y0,
            method=v['method'],jac=lambda t,y:eq.jacobian(clock,y,arm),
            rtol=v['rtol'],atol=v['atol'],dense_output=True)
        if not sol.success or sol.t[-1]!=end:raise RuntimeError(f'{ci}/{pi}/{context}/{count}/{arm}/{solver}: {sol.message}')
        times=np.arange(round(start/cfg['sample_interval']),round(end/cfg['sample_interval'])+1)*cfg['sample_interval']
        values=sol.sol(times).T;values[0]=y0;values[-1]=sol.y[:,-1]
        parts.append((times,values,sol.t,sol.y.T))
        diagnostics.append(dict(success=bool(sol.success),reached_end=bool(sol.t[-1]==end),nfev=int(sol.nfev),njev=int(sol.njev),nlu=int(sol.nlu)))
        y0=sol.y[:,-1].copy()
    out={}
    for prefix,eq,meta,group in [('prefix',eq0,meta0,parts[:1]),('post',eq1,meta1,parts[1:])]:
        times=np.concatenate([a[0][1:] if k else a[0] for k,a in enumerate(group)])
        values=np.concatenate([a[1][1:] if k else a[1] for k,a in enumerate(group)])
        it=np.concatenate([a[2][1:] if k else a[2] for k,a in enumerate(group)])
        iy=np.concatenate([a[3][1:] if k else a[3] for k,a in enumerate(group)])
        out.update({prefix+'_'+key:value for key,value in meta.items()})
        out.update({prefix+'_times':times,prefix+'_state':values,prefix+'_internal_times':it,prefix+'_internal_state':iy,
            prefix+'_rhs':np.stack([eq.rhs(t,y,arm) for t,y in zip(times,values)]),
            prefix+'_signal':np.stack([eq.reception(y,t,arm)[0] for t,y in zip(times,values)]),
            prefix+'_initial':values[0].copy(),prefix+'_origin_amount':eq.V[eq.targets,None]*values[0,:4*eq.n].reshape(eq.n,4)[eq.targets],
            prefix+'_physical_upper':invariant_bounds(eq,values[0])})
    n=eq1.n;state=out['post_state'];times=out['post_times'];windows=[]
    for t in cfg['readout_times']:
        hi=round((t-cfg['division_time'])/cfg['sample_interval']);lo=round((t-cfg['readout_window']-cfg['division_time'])/cfg['sample_interval'])
        windows.append(((state[hi,5*n:7*n]-state[lo,5*n:7*n])/cfg['readout_window']).reshape(n,2))
    out.update(window_GN=np.asarray(windows),event_before=before,event_after=after,
        boundary_before=np.stack([a[1][-1] for a in parts[1:-1]]),
        boundary_after=np.stack([a[1][0] for a in parts[2:]]),
        boundary_times=np.asarray(cfg['segments'][2:-1]),root_supported=np.array(context=='common'))
    if context=='common':
        for key in ['state','secondary_state','rhs','jacobian','eigenvalues','qualified']:
            out['root_'+key]=initial['reference_root_'+key][ci,pi,eq1.profiles]
        marks=[round((t-cfg['division_time'])/cfg['sample_interval']) for t in cfg['readout_times']]
        raw=state[marks,:4*n].reshape(len(marks),n,4)[:,eq1.targets]
        out['root_distance']=np.max(abs((raw-out['root_state'])/eq1.B),axis=-1)
        out['root_settled']=out['root_qualified'][None,:]&(out['root_distance']<=cfg['limits']['common_root_match'])
    return out,dict(segments=diagnostics)


def readouts(cfg,initial,cache):
    """All every-daughter flags remain visible before family/preparation reduction."""
    B=TristableCircuit(cfg['parameters'],cfg['common_signal']).upper_bounds
    C,M,H,K,A,P,T=2,2,2,2,2,cfg['populations'],len(cfg['readout_times'])
    shape=(C,M,H,K,A,P,T,2,2)
    GN=np.full(shape+(2,),np.nan);raw=np.full(shape+(4,),np.nan)
    ligand=np.full(shape,np.nan);signal=ligand.copy();production=np.full((C,M,H,K,A,P,2,2),np.nan)
    root_distance=np.full(shape,np.nan);root_qualified=np.zeros(shape[:6]+shape[7:],bool)
    member_mask=np.zeros((K,2),bool);member_mask[0,0]=True;member_mask[1]=True
    for ci in range(C):
      for mi,solver in enumerate(cfg['solvers']):
       for hi,context in enumerate(cfg['contexts']):
        for ki,count in enumerate(cfg['counts']):
         for ai,arm in enumerate(cfg['interventions']):
          for pi in range(P):
            key=(ci,pi,context,count,arm,solver)
            case=cache.readout_case(key) if hasattr(cache,'readout_case') else cache[key]
            n=len(case['post_capacities']);m=len(case['post_target_indices']);idx=case['post_target_indices'];V=case['post_capacities'][idx]
            marks=[round((t-cfg['division_time'])/cfg['sample_interval']) for t in cfg['readout_times']]
            xy=case['post_state'][marks,:4*n].reshape(T,n,4)[:,idx]/B
            gn=case['window_GN'][:,idx]/B[:2]
            for j in range(m):
                fi=int(case['post_target_profiles'][j]);di=j%2 if count=='divided' else 0
                slot=(ci,mi,hi,ki,ai,pi,slice(None),fi,di)
                GN[slot]=gn[:,j];raw[slot]=xy[:,j]
                ligand[slot]=case['post_state'][marks,4*n+idx[j]];signal[slot]=case['post_signal'][marks,idx[j]]
                dominant=fi
                prod=case['post_state'][-1,7*n:7*n+4*m].reshape(m,4)[j,dominant]
                production[ci,mi,hi,ki,ai,pi,fi,di]=prod/case['post_origin_amount'][j,dominant]
                if context=='common':
                    root_distance[slot]=case['root_distance'][:,j]
                    root_qualified[ci,mi,hi,ki,ai,pi,fi,di]=case['root_qualified'][j]
    codes=np.full(GN.shape[:-1],-1,int);finite=np.isfinite(GN[...,0]);codes[finite]=activity_bands(GN[...,0][finite],GN[...,1][finite],[1.,1.])
    expected=np.asarray([1,0])[None,None,None,None,None,None,None,:,None]
    late=[T-2,T-1];stable=[0,T-2,T-1]
    active=member_mask[None,None,None,:,None,None,None,None,:]
    member=member_mask[None,None,None,:,None,None,None,:]
    band_retained=(np.take(codes,late,axis=6)==expected).all(6)&member
    # Source profile belongs to G/N family, never to a fixed spatial slot.
    turnover=(production>=cfg['limits']['dominant_production_turnover'])&member
    daughter_retention=band_retained&turnover
    family_retention=(daughter_retention|~member).all(-1)
    paired_retention=family_retention.all(-1)
    sham=raw[:,:,:,:,0:1];distance=np.max(abs(raw-sham),axis=-1)
    sham_codes=codes[:,:,:,:,0]
    sham_stability=(np.take(sham_codes,stable,axis=5)==np.asarray([1,0])[None,None,None,None,None,None,:,None]).all(5)
    sham_stability &= member_mask[None,None,None,:,None,None,:]
    recovered=(np.take(distance,late,axis=6)<=cfg['limits']['perturbed_recovery']).all(6)&daughter_retention&sham_stability[:,:,:,:,None]
    family_recovery=(recovered|~member).all(-1);paired_recovery=family_recovery.all(-1)
    mother=GN[:,:,:,0:1,0:1,:,:,:,0:1]
    mother_distance=np.sqrt(np.mean((GN-mother)**2,axis=-1))
    mother_stable=sham_stability[:,:,:,0,:,:,0]
    inherited=(np.take(mother_distance,late,axis=6)<=cfg['limits']['division_GN_distance']).all(6)&daughter_retention&mother_stable[:,:,:,None,None,:,:,None]
    family_inheritance=(inherited|~member).all(-1)
    paired_inheritance=family_inheritance.all(-1)
    pulse_i=cfg['readout_times'].index(cfg['pulse']['end'])
    response=GN[:,:,:,:,1,:,pulse_i]-GN[:,:,:,:,0,:,pulse_i]
    family_response=np.empty((C,M,H,K,P,2,2));family_response.fill(np.nan)
    for ki,count in enumerate(cfg['counts']):
        weights=np.asarray(cfg['division_fractions']) if count=='divided' else np.array([1.,0.])
        family_response[:,:,:,ki]=np.nansum(response[:,:,:,ki]*weights[None,None,None,None,None,:,None],axis=-2)
    contrast=np.max(abs(family_response[...,0,:]-family_response[...,1,:]),axis=-1)
    pulse_displacement=np.max(abs(raw[:,:,:,:,1,:,pulse_i]-raw[:,:,:,:,0,:,pulse_i]),axis=-1)
    window_displacement=np.max(abs(response),axis=-1)
    effective=(window_displacement>=cfg['limits']['response_floor'])&member_mask[None,None,None,:,None,None,:]
    settled=(root_distance[:,:,:,:,:,:,-1]<=cfg['limits']['common_root_match'])&member&root_qualified
    settled[:,:,1]=False
    settled_family=(settled|~member).all(-1)
    joint=paired_inheritance.all(4)&paired_recovery[:,:,:,:,1]&(contrast>=cfg['limits']['response_floor'])
    common_joint=joint[:,:,0]&settled_family[:,:,0].all((-1,-3))
    flags=dict(band_retention=band_retained,daughter_retention=daughter_retention,family_retention=family_retention,
        paired_retention=paired_retention,daughter_recovery=recovered,family_recovery=family_recovery,
        paired_recovery=paired_recovery,turnover=turnover,pulse_effective=effective,
        pulse_resolved=contrast>=cfg['limits']['response_floor'],memory_with_response=joint,
        sham_stability=sham_stability,daughter_inheritance=inherited,family_inheritance=family_inheritance,
        paired_inheritance=paired_inheritance,common_memory_with_response=common_joint,
        root_settled_daughters=settled,root_settled_families=settled_family)
    robust={key:values.all(0) for key,values in flags.items()}
    mismatches={key:np.argwhere(values[0]!=values[1]).tolist() for key,values in flags.items()}
    mismatches['codes']=np.argwhere(codes[0]!=codes[1]).tolist()
    return clean(dict(source_dt=initial['source_dt'],contexts=cfg['contexts'],counts=cfg['counts'],arms=cfg['interventions'],
        member_mask=member_mask,GN=GN,raw_GNRE=raw,ligand=ligand,signal=signal,codes=codes,
        production_ratio=production,passive_inherited_fraction=np.exp(-np.array([cfg['parameters']['kdg'],cfg['parameters']['kdn'],cfg['parameters']['kdfr']])*(cfg['duration']-cfg['division_time'])),
        root_distance=root_distance,recovery_distance=distance,mother_GN_distance=mother_distance,response_GN=response,
        family_response_GN=family_response,pulse_contrast=contrast,pulse_displacement=pulse_displacement,pulse_window_displacement=window_displacement,
        **flags,robust=robust,source_mismatches=mismatches))
