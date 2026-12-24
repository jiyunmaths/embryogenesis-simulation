"""Localized instruction/withdrawal with full conservative local ligand dynamics."""
from __future__ import annotations
import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import csc_matrix
from embryo.noise_formation import cell_terms,ligand_production,activity_bands
from embryo.progenitor_formation import production_bounds
from embryo.growing_local_transport import ring_geometry,conservative_flow
from embryo.tristable import TristableCircuit,_hill_derivative
ARMS=['sham','low_withdraw','high_withdraw','low_hold','high_hold']

def validate(cfg):
    if cfg['arms']!=ARMS or list(cfg['solvers'])!=['BDF','Radau']:raise ValueError('Five declared arms and BDF/Radau required')
    sample=cfg['sample_interval'];marks=cfg['readout_times'];clocks=[cfg['duration'],cfg['pulse_end'],cfg['readout_window'],*marks]
    if not(sample>0 and 0<cfg['pulse_end']<cfg['duration'] and marks[0]==cfg['pulse_end'] and marks[-1]==cfg['duration'] and len(marks)==3 and marks==sorted(set(marks)) and cfg['readout_window']>0):raise ValueError('Declared pulse and readout clocks required')
    V=np.asarray(cfg['capacities'])
    if V.shape!=(cfg['cells'],) or not np.isfinite(V).all() or not(V>0).all():raise ValueError('Positive physical capacities required')
    if any(not np.isclose(t/sample,round(t/sample),rtol=0,atol=1e-10) for t in clocks) or not(0<cfg['low_gain']<1 and cfg['high_offset']>0):raise ValueError('Aligned clocks and finite instructions required')

def extract_initial(cfg,parent,parent_initial):
    s=cfg['source'];clocks=s['timestep_indices'];si=s['sample_index'];wi=s['readout_index'];B=production_bounds(cfg['parameters'])
    f=s['fields'];initial=dict(x=parent[f['state']][clocks,si].copy(),F=parent[f['ligand']][clocks,si].copy(),production=parent[f['production']][clocks,si].copy(),degradation=parent[f['degradation']][clocks,si].copy(),donor_GN=parent[f['window_GN']][clocks,wi].copy(),initial_total=parent_initial['initial_total'].copy(),ids=parent['ids'].copy(),capacities=parent['capacities_divided'].copy(),source_dt=parent['dt'][clocks].copy())
    codes=activity_bands(initial['donor_GN'][...,0],initial['donor_GN'][...,1],B[:2]);targets=np.full((2,len(initial['ids'])),-1,int)
    for di,code in enumerate([1,0]):
        common=(codes==code).all(0)
        for pi in range(common.shape[0]):
            ids=np.flatnonzero(common[pi]);targets[di,pi]=int(ids[0]) if len(ids) else -1
    initial.update(source_codes=codes,targets=targets);return initial

def reception(cfg,arm,time,target,first_segment=False):
    if arm not in ARMS:raise ValueError('Unknown instruction arm')
    gain=np.ones(cfg['cells']);offset=np.zeros(cfg['cells']);active=arm.endswith('_hold') or(arm.endswith('_withdraw') and(time<cfg['pulse_end'] or first_segment))
    if target>=0 and active:
        if arm.startswith('low'):gain[target]=cfg['low_gain']
        elif arm.startswith('high'):offset[target]=cfg['high_offset']
    return gain,offset

class Equations:
    """RHS is vectorized; the analytic sparse Jacobian is computed only on request."""
    def __init__(self,cfg,capacities=None):
        self.cfg=cfg;self.n=cfg['cells'];self.V=np.asarray(capacities if capacities is not None else cfg['capacities']);self.geometry=ring_geometry(self.V,cfg['diffusivity']);self.L=self.geometry['laplacian'];self.cell=TristableCircuit(cfg['parameters'],cfg['initial_ligand'])
    def rhs(self,y,gain,offset):
        n=self.n;x=y[:4*n].reshape(n,4);F=y[4*n:5*n];S=gain*F+offset;p=self.cfg['parameters'];l=self.cfg['ligand_parameters'];pg,dg,pn,dn,pr,dr,de=cell_terms(p,*x.T,S);out=np.zeros(7*n+2,dtype=np.result_type(y,float));out[:4*n]=np.stack([pg-dg,pn-dn,pr-dr,de],-1).ravel();q=ligand_production(l,x[:,1]);out[4*n:5*n]=q-l['kdf']*F+conservative_flow(F,self.V,self.geometry['edge_conductances']);out[5*n:7*n]=x[:,:2].ravel();out[-2:]=self.V@q,l['kdf']*(self.V@F);return out
    def jacobian(self,y,gain,offset):
        n=self.n;x=y[:4*n].reshape(n,4);F=y[4*n:5*n];S=gain*F+offset;l=self.cfg['ligand_parameters'];J=np.zeros((7*n+2,7*n+2),dtype=np.result_type(y,float))
        for i in range(n):
            sl=slice(4*i,4*i+4);J[sl,sl]=self.cell.jacobian(x[i],S[i]);J[sl,4*n+i]=gain[i]*self.cell.signal_derivative(x[i],S[i]);J[5*n+2*i,4*i]=1.;J[5*n+2*i+1,4*i+1]=1.
        qp=l['vsf']*_hill_derivative(x[:,1],l['Kaf'],l['z']);J[4*n:5*n,4*n:5*n]=self.L-l['kdf']*np.eye(n);J[4*n+np.arange(n),4*np.arange(n)+1]=qp;J[-2,4*np.arange(n)+1]=self.V*qp;J[-1,4*n:5*n]=l['kdf']*self.V;return csc_matrix(J)

def solve_case(cfg,initial,source_clock,pi,arm,solver):
    validate(cfg);n=cfg['cells'];eq=Equations(cfg,initial['capacities']);v=cfg['solvers'][solver];direction=0 if arm.startswith('low') else 1 if arm.startswith('high') else -1;target=int(initial['targets'][direction,pi]) if direction>=0 else -1
    y0=np.r_[initial['x'][source_clock,pi].ravel(),initial['F'][source_clock,pi],np.zeros(2*n),initial['production'][source_clock,pi],initial['degradation'][source_clock,pi]];samples=[];internal=[];counts=[];solutions=[]
    for phase,(start,end) in enumerate([(0.,cfg['pulse_end']),(cfg['pulse_end'],cfg['duration'])]):
        gain,offset=reception(cfg,arm,start,target,first_segment=phase==0);sol=solve_ivp(lambda t,y:eq.rhs(y,gain,offset),(start,end),y0,method=v['method'],jac=lambda t,y:eq.jacobian(y,gain,offset),rtol=v['rtol'],atol=v['atol'],dense_output=True)
        if not sol.success or sol.t[-1]!=end:raise RuntimeError(f'{source_clock}/{pi}/{arm}/{solver} phase{phase}: {sol.message}')
        times=np.arange(round(start/cfg['sample_interval']),round(end/cfg['sample_interval'])+1)*cfg['sample_interval'];values=sol.sol(times).T;values[0]=y0;values[-1]=sol.y[:,-1]
        if phase:times=times[1:];values=values[1:]
        samples.append((times,values));internal.append((sol.t[1:] if phase else sol.t,sol.y.T[1:] if phase else sol.y.T));counts.append(dict(nfev=sol.nfev,njev=sol.njev,nlu=sol.nlu,success=bool(sol.success),reached_end=bool(sol.t[-1]==end)));solutions.append(sol);y0=sol.y[:,-1].copy()
    times=np.concatenate([a for a,b in samples]);state=np.concatenate([b for a,b in samples]);it=np.concatenate([a for a,b in internal]);iy=np.concatenate([b for a,b in internal]);signal=np.empty((len(times),n));rhs=np.empty_like(state)
    for i,t in enumerate(times):gain,offset=reception(cfg,arm,t,target);signal[i]=gain*state[i,4*n:5*n]+offset;rhs[i]=eq.rhs(state[i],gain,offset)
    windows=[]
    for t in cfg['readout_times']:
        hi=round(t/cfg['sample_interval']);lo=round((t-cfg['readout_window'])/cfg['sample_interval']);windows.append(((state[hi,5*n:7*n]-state[lo,5*n:7*n])/cfg['readout_window']).reshape(n,2))
    return dict(times=times,state=state,internal_times=it,internal_state=iy,window_GN=np.asarray(windows),signal=signal,rhs=rhs,initial=state[0].copy(),boundary_before=solutions[0].y[:,-1].copy(),boundary_after=solutions[1].y[:,0].copy(),target=np.array(target)),counts

def readouts(cfg,initial,cache):
    B=production_bounds(cfg['parameters']);C=len(initial['source_dt']);M=len(cfg['solvers']);T=len(cfg['readout_times']);A=len(ARMS);P=cfg['populations'];n=cfg['cells'];GN=np.empty((C,M,T,A,P,n,2));raw=np.empty((C,M,T,A,P,n,4));signals=np.empty((C,M,T,A,P,n));marks=[round(t/cfg['sample_interval']) for t in cfg['readout_times']]
    for ci in range(C):
        for mi,solver in enumerate(cfg['solvers']):
            for ai,arm in enumerate(ARMS):
                for pi in range(P):
                    case=cache.readout_case((ci,pi,arm,solver)) if hasattr(cache,'readout_case') else cache[(ci,pi,arm,solver)];GN[ci,mi,:,ai,pi]=case['window_GN']/B[:2];raw[ci,mi,:,ai,pi]=case['state'][marks,:4*n].reshape(T,n,4)/B;signals[ci,mi,:,ai,pi]=case['signal'][marks]
    codes=activity_bands(GN[...,0],GN[...,1],[1.,1.]);counts=np.stack([(codes==k).sum(-1) for k in range(4)],-1);V=initial['capacities'];fractions=np.stack([((codes==k)*V).sum(-1)/V.sum() for k in range(4)],-1);delta=GN-GN[:,:,:,0:1];rms=np.sqrt(np.mean(delta**2,-1));eligible=initial['targets']>=0
    shape=(C,M,2,P);effective=np.zeros(shape,bool);held_effective=np.zeros(shape,bool);held_sustained=np.zeros(shape,bool);sham_stable=np.zeros(shape,bool);recovered=np.zeros(shape,bool);persisted=np.zeros(shape,bool);coexpressed=np.zeros(shape,bool);other=np.zeros(shape,bool)
    targetGN=np.full((C,M,T,A,2,P,2),np.nan);targetcodes=np.full((C,M,T,A,2,P),-1,int);targetrms=np.full((C,M,T,A,2,P),np.nan);targetsignal=np.full((C,M,T,A,2,P),np.nan);source_distance=np.full((C,M,T,A,2,P),np.nan);directed=np.full((C,M,T,2,P,2),np.nan);held_directed=directed.copy();neighbor=np.full((C,M,T,2,P),np.nan);held_neighbor=neighbor.copy();non_target=neighbor.copy();held_non_target=neighbor.copy()
    for di,(withdraw,hold,opposite,sign) in enumerate([(1,3,0,np.array([-1.,1.])),(2,4,1,np.array([1.,-1.]))]):
        for pi,target in enumerate(initial['targets'][di]):
            if target<0:continue
            original=initial['source_codes'][:,pi,target];targetGN[:,:,:,:,di,pi]=GN[:,:,:,:,pi,target];targetcodes[:,:,:,:,di,pi]=codes[:,:,:,:,pi,target];targetrms[:,:,:,:,di,pi]=rms[:,:,:,:,pi,target];targetsignal[:,:,:,:,di,pi]=signals[:,:,:,:,pi,target];source_distance[:,:,:,:,di,pi]=np.sqrt(np.mean((GN[:,:,:,:,pi,target]-initial['donor_GN'][:,pi,target][:,None,None,None,:]/B[:2])**2,-1));d=delta[:,:,:,withdraw,pi,target]*sign;hd=delta[:,:,:,hold,pi,target]*sign;directed[:,:,:,di,pi]=d;held_directed[:,:,:,di,pi]=hd
            sham_stable[:,:,di,pi]=(codes[:,:,:,0,pi,target]==original[:,None,None]).all(-1);effective[:,:,di,pi]=(codes[:,:,0,withdraw,pi,target]==opposite)&(d[:,:,0]>.1).all(-1);held_effective[:,:,di,pi]=(codes[:,:,0,hold,pi,target]==opposite)&(hd[:,:,0]>.1).all(-1)
            recovered[:,:,di,pi]=effective[:,:,di,pi]&sham_stable[:,:,di,pi]&(codes[:,:,1:,withdraw,pi,target]==original[:,None,None]).all(-1)&(rms[:,:,1:,withdraw,pi,target]<=.05).all(-1);persisted[:,:,di,pi]=effective[:,:,di,pi]&(codes[:,:,1:,withdraw,pi,target]==opposite).all(-1);coexpressed[:,:,di,pi]=effective[:,:,di,pi]&(codes[:,:,1:,withdraw,pi,target]==2).all(-1);other[:,:,di,pi]=effective[:,:,di,pi]&(codes[:,:,1:,withdraw,pi,target]==3).all(-1);held_sustained[:,:,di,pi]=(codes[:,:,:,hold,pi,target]==opposite).all(-1)&(hd>.1).all((-1,-2))
            neighbors=np.array([(target-1)%n,(target+1)%n]);others=np.arange(n)!=target
            neighbor[:,:,:,di,pi]=np.sqrt(np.mean(delta[:,:,:,withdraw,pi,neighbors,:]**2,axis=(-2,-1)));held_neighbor[:,:,:,di,pi]=np.sqrt(np.mean(delta[:,:,:,hold,pi,neighbors,:]**2,axis=(-2,-1)));non_target[:,:,:,di,pi]=np.sqrt(np.mean(delta[:,:,:,withdraw,pi,others,:]**2,axis=(-2,-1)));held_non_target[:,:,:,di,pi]=np.sqrt(np.mean(delta[:,:,:,hold,pi,others,:]**2,axis=(-2,-1)))
    flags=dict(effective=effective,held_effective=held_effective,held_sustained=held_sustained,sham_stable=sham_stable,sham_unstable=eligible[None,None]&~sham_stable,recovered=recovered,persisted=persisted,coexpressed=coexpressed,other=other,ineligible=np.broadcast_to(~eligible,(C,M,2,P)).copy(),unresolved=effective&~recovered&~persisted,ineffective=eligible[None,None]&~effective)
    robust={key+'_both':value.all(0) for key,value in flags.items()};robust['eligible']=eligible
    source_mismatches={key:np.argwhere(value[0]!=value[1]).tolist() for key,value in flags.items()};source_mismatches['target_codes']=np.argwhere(targetcodes[0]!=targetcodes[1]).tolist();source_mismatches['target_GN_difference']=targetGN[0]-targetGN[1]
    out=dict(source_dt=initial['source_dt'],source_sensitive=np.logical_or.reduce([v[0]!=v[1] for v in flags.values()]),source_codes=initial['source_codes'],targets=initial['targets'],eligible=eligible,GN=GN,codes=codes,counts=counts,capacity_fractions=fractions,cell_rms_vs_sham=rms,population_rms_vs_sham=np.sqrt(np.mean(delta**2,(-2,-1))),raw_full_rms_vs_sham=np.sqrt(np.mean((raw-raw[:,:,:,0:1])**2,(-2,-1))),target_GN=targetGN,target_codes=targetcodes,target_rms_vs_sham=targetrms,target_signal=targetsignal,target_rms_from_source=source_distance,directed=directed,held_directed=held_directed,neighbor_rms_vs_sham=neighbor,held_neighbor_rms_vs_sham=held_neighbor,non_target_rms_vs_sham=non_target,held_non_target_rms_vs_sham=held_non_target,**flags,robust=robust,source_mismatches=source_mismatches)
    def clean(v):
        if isinstance(v,np.ndarray):return clean(v.tolist())
        if isinstance(v,list):return [clean(x) for x in v]
        if isinstance(v,dict):return {k:clean(x) for k,x in v.items()}
        if isinstance(v,float) and not np.isfinite(v):return None
        return v
    return clean(out)

def response_rows(cfg,out):
    fields=['effective','held_effective','held_sustained','sham_stable','sham_unstable','recovered','persisted','coexpressed','other','unresolved','ineffective','ineligible'];rows=[];eligible=np.asarray(out['eligible'])
    for ci in range(2):
        for mi,solver in enumerate(cfg['solvers']):
            for di,direction in enumerate(['low','high']):
                per=[dict(population_id=pi,target=int(out['targets'][di][pi]),eligible=bool(eligible[di,pi]),**{k:bool(out[k][ci][mi][di][pi]) for k in fields}) for pi in range(cfg['populations'])];rows.append(dict(source_clock=ci,source_dt=out['source_dt'][ci],solver=solver,direction=direction,eligible_count=int(eligible[di].sum()),effective_count=sum(p['effective'] for p in per),effective_sham_stable_count=sum(p['effective'] and p['sham_stable'] for p in per),preparations=per,totals={k:sum(p[k] for p in per) for k in fields}))
    robust=[]
    for mi,solver in enumerate(cfg['solvers']):
        for di,direction in enumerate(['low','high']):
            per=[dict(population_id=pi,target=int(out['targets'][di][pi]),eligible=bool(eligible[di,pi]),**{k:bool(out['robust'][k+'_both'][mi][di][pi]) for k in fields}) for pi in range(cfg['populations'])];robust.append(dict(solver=solver,direction=direction,all_preparations=cfg['populations'],eligible_count=int(eligible[di].sum()),effective_both_count=sum(p['effective'] for p in per),sham_stable_both_count=sum(p['sham_stable'] for p in per),effective_and_stable_both_count=sum(p['effective'] and p['sham_stable'] for p in per),recovered_both_count=sum(p['recovered'] for p in per),preparations=per,totals={k:sum(p[k] for p in per) for k in fields}))
    return rows,robust
