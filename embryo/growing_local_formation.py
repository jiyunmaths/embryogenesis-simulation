"""One conservative cleavage with finite-volume local ligand dynamics."""
from __future__ import annotations
import copy
import numpy as np
from scipy.integrate import solve_ivp
from embryo.growing_local_transport import ring_geometry,conservative_flow,cfl_number
from embryo.tristable import TristableCircuit,_hill,_hill_derivative
from embryo.noise_formation import cell_terms,ligand_production
from embryo.progenitor_formation import production_bounds

ARMS=['undivided','divided']
ARRAY_STATS=['hits','correction','upper_hits','weighted_hits','weighted_correction','noise_hits','noise_correction','noise_weighted_hits','noise_weighted_correction']
CLASS_STATS=['class_hits','class_correction','class_noise_hits','class_noise_correction']
CLASS_META=['class_capacities','class_counts','class_cell_steps','class_cell_time','class_noise_cell_steps','class_noise_cell_time']
SCALAR_STATS=['steps','cell_steps','cell_time','capacity_steps','noise_cell_steps','noise_cell_time','noise_capacity_steps','max_budget','max_shared','max_transport','all_physical']

def validate(cfg):
    h=cfg['fine_step'];clocks=[cfg['duration'],cfg['division_time'],cfg['noise_stop'],cfg['sample_interval'],cfg['readout_window'],*cfg['readout_times']]
    if cfg['context']!='local' or cfg['arms']!=ARMS or cfg['coarse_factor']!=2 or h<=0 or any(t<=cfg['division_time'] for t in cfg['readout_times']) or any(not np.isclose(t/(2*h),round(t/(2*h)),rtol=0,atol=1e-10) for t in clocks):raise ValueError('Declared arms and aligned clocks required')
    for V in [np.ones(cfg['cells']),np.tile(cfg['daughter_fractions'],cfg['cells'])]:
        g=ring_geometry(V,cfg['diffusivity'])
        if cfl_number(V,g['edge_conductances'],2*h,cfg['ligand_parameters']['kdf'])>cfg['limits']['local_cfl']:raise ValueError('Registered positivity CFL fails')
    f=np.asarray(cfg['daughter_fractions'])
    if f.shape!=(2,) or not(f>0).all() or abs(f.sum()-1)>1e-15 or not(0<cfg['division_time']<cfg['noise_stop']<cfg['duration']):raise ValueError('Conservative division during noise required')

def daughter_draws(maternal,branch,fractions):
    f=fractions[0];result=np.empty(maternal.shape[:-2]+(2*maternal.shape[-2],maternal.shape[-1]))
    result[...,::2,:]=np.sqrt(f)*maternal+np.sqrt(1-f)*branch
    result[...,1::2,:]=np.sqrt(1-f)*maternal-np.sqrt(f)*branch
    return result

class Ensemble:
    def __init__(self,cfg,initial,ids):
        self.cfg=cfg;self.x=initial['x'][ids].copy();self.F=initial['F'][ids].copy();self.V=np.ones(cfg['cells']);self.B=production_bounds(cfg['parameters'])
        self.integral_GN=np.zeros(self.x.shape[:-1]+(2,));self.initial_total=self.F.sum(-1);self.P=np.zeros(len(ids));self.D=np.zeros(len(ids))
        for name in ARRAY_STATS:setattr(self,name,np.zeros((len(ids),4),dtype=np.int64 if name in ['hits','upper_hits','noise_hits'] else float))
        self.steps=self.cell_steps=self.noise_cell_steps=0;self.cell_time=self.capacity_steps=self.noise_cell_time=self.noise_capacity_steps=0.
        self.max_budget=self.max_shared=self.max_transport=0.;self.all_physical=True;self.cache();self.reset_classes()
    def cache(self):
        self.unit_capacity=bool(np.array_equal(self.V,np.ones(len(self.V))));self.volume=self.V.sum();self.inverse=(1/self.cfg['omega'])/self.V;self.Vview=self.V[None,:,None];self.geometry=ring_geometry(self.V,self.cfg['diffusivity'])
    def reset_classes(self):
        self.class_capacities=np.unique(self.V);self.class_counts=np.array([(self.V==v).sum() for v in self.class_capacities]);self.class_indices=[np.flatnonzero(self.V==v) for v in self.class_capacities]
        for field in CLASS_STATS:setattr(self,field,np.zeros((len(self.x),len(self.class_capacities),4),dtype=np.int64 if 'hits' in field else float))
        for field in ['class_cell_steps','class_cell_time','class_noise_cell_steps','class_noise_cell_time']:setattr(self,field,np.zeros(len(self.class_capacities)))
    def fork(self):
        new=copy.copy(self)
        for name,value in self.__dict__.items():
            if isinstance(value,np.ndarray):setattr(new,name,value.copy())
        new.x=np.repeat(self.x,2,axis=-2);new.F=np.repeat(self.F,2,axis=-1);new.integral_GN=np.repeat(self.integral_GN,2,axis=-2)
        new.V=np.repeat(self.V,2)*np.tile(self.cfg['daughter_fractions'],len(self.V));new.cache();new.reset_classes();return new
    def step(self,dt,xi,noise_on):
        x,F=self.x,self.F;p=self.cfg['parameters'];l=self.cfg['ligand_parameters']
        pg,dg,pn,dn,pr,dr,de=cell_terms(p,*np.moveaxis(x,-1,0),F);new=np.empty_like(x)
        inverse=self.inverse
        for j,(prod,loss) in enumerate([(pg,dg),(pn,dn),(pr,dr)]):
            new[...,j]=x[...,j]+dt*(prod-loss)
            if noise_on:new[...,j]+=np.sqrt(dt*(prod+loss)*inverse)*xi[...,j]
        new[...,3]=x[...,3]+dt*de
        delta=-np.minimum(new,0.);hits=new<0;delta[...,3]+=np.maximum(new[...,3]-1.,0.);hits[...,3]|=new[...,3]>1.
        self.hits+=hits.sum(-2);self.correction+=delta.sum(-2);self.upper_hits+=(new>self.B).sum(-2)
        self.weighted_hits+=(hits*self.Vview).sum(-2);self.weighted_correction+=(delta*self.Vview).sum(-2)
        n=len(self.V);volume=self.volume;self.steps+=1;self.cell_steps+=n;self.cell_time=self.cell_steps*dt;self.capacity_steps+=volume
        if noise_on:
            self.noise_hits+=hits.sum(-2);self.noise_correction+=delta.sum(-2);self.noise_weighted_hits+=(hits*self.Vview).sum(-2);self.noise_weighted_correction+=(delta*self.Vview).sum(-2)
            self.noise_cell_steps+=n;self.noise_cell_time=self.noise_cell_steps*dt;self.noise_capacity_steps+=volume
        for ci,indices in enumerate(self.class_indices):
            self.class_hits[:,ci]+=hits[:,indices].sum(-2);self.class_correction[:,ci]+=delta[:,indices].sum(-2)
            if noise_on:self.class_noise_hits[:,ci]+=hits[:,indices].sum(-2);self.class_noise_correction[:,ci]+=delta[:,indices].sum(-2)
        self.class_cell_steps+=self.class_counts;self.class_cell_time=self.class_cell_steps*dt
        if noise_on:self.class_noise_cell_steps+=self.class_counts;self.class_noise_cell_time=self.class_noise_cell_steps*dt
        np.maximum(new,0.,out=new);np.minimum(new[...,3],1.,out=new[...,3])
        q=ligand_production(l,x[...,1])
        source=(q*self.V).sum(-1);amount=(F*self.V).sum(-1)
        flow=conservative_flow(F,self.V,self.geometry['edge_conductances']);dF=q-l['kdf']*F+flow
        flux_residual=abs((flow*self.V).sum(-1))/np.maximum(1.,(abs(flow)*self.V).sum(-1))
        self.max_transport=max(self.max_transport,float(flux_residual.max()))
        self.P+=dt*source;self.D+=dt*l['kdf']*amount;self.x,self.F=new,F+dt*dF;self.integral_GN+=dt*new[...,:2]
        Q=(self.F*self.V).sum(-1) if n!=self.cfg['cells'] else self.F.sum(-1)
        scale=np.maximum.reduce([self.initial_total,abs(self.P),abs(self.D)])
        self.max_budget=max(self.max_budget,float((abs(Q-self.initial_total-self.P+self.D)/scale).max()));self.max_shared=max(self.max_shared,float(np.ptp(self.F,axis=-1).max()))
        self.all_physical &= bool(np.isfinite(new).all() and np.isfinite(self.F).all() and(new>=0).all() and(self.F>=0).all() and(new[...,3]<=1).all())
        if not self.all_physical:raise FloatingPointError('Nonphysical growing formation state')

def simulate(cfg,initial,batch,progress=None,noise=True):
    validate(cfg);ids=batch['ids'];h=cfg['fine_step'];steps=round(cfg['duration']/h);event=round(cfg['division_time']/h);stop=round(cfg['noise_stop']/h);sample=round(cfg['sample_interval']/h);window=round(cfg['readout_window']/h)
    marks={round(t/h):i for i,t in enumerate(cfg['readout_times'])};N=cfg['cells'];P=len(ids);T=len(marks);prefix_samples=event//sample;post_samples=(steps-event)//sample
    undiv=[Ensemble(cfg,initial,ids),Ensemble(cfg,initial,ids)];div=None;out=dict(ids=np.asarray(ids),dt=np.array([h,2*h]),prefix_times=np.arange(1,prefix_samples+1)*cfg['sample_interval'],post_times=cfg['division_time']+np.arange(1,post_samples+1)*cfg['sample_interval'],capacities_undivided=np.ones(N),capacities_divided=np.tile(cfg['daughter_fractions'],N),family_divided=np.repeat(np.arange(N),2))
    for stage,S,n in [('prefix',prefix_samples,N),('undivided',post_samples,N),('divided',post_samples,2*N)]:
        for field,tail in [('state',(4,)),('ligand',()),('block_GN',(2,)),('integral_GN',(2,))]:out[stage+'_'+field]=np.empty((2,S,P,n)+tail)
        for field in ['production','degradation']:out[stage+'_'+field]=np.empty((2,S,P))
    for arm,n in [('undivided',N),('divided',2*N)]:
        out[arm+'_window_GN']=np.empty((2,T,P,n,2));out[arm+'_old_state']=np.empty((2,T,P,n,4));out[arm+'_old_ligand']=np.empty((2,T,P,n));out[arm+'_last_xi']=np.empty((2,T,P,n,3))
    for field in ['coarse_xi','temporal_bridge','branch_xi','branch_temporal_bridge']:out[field]=np.empty((T,P,N,3))
    out['last_noise_on']=np.empty((2,T),bool)
    rng=np.random.Generator(np.random.PCG64(batch['noise_seed']));temporal=np.random.Generator(np.random.PCG64(batch['bridge_seed']));branch=np.random.Generator(np.random.PCG64(batch['branch_seed']));branch_temporal=np.random.Generator(np.random.PCG64(batch['branch_bridge_seed']))
    zeros=np.zeros((P,N,3));blocks={'undivided':np.zeros((2,P,N,2))};averages={'undivided':np.zeros((2,P,N,2))}
    def save_sample(stage,index,systems):
        for ri,s in enumerate(systems):
            for field,value in [('state',s.x),('ligand',s.F),('integral_GN',s.integral_GN),('production',s.P),('degradation',s.D)]:out[stage+'_'+field][ri,index]=value
        out[stage+'_block_GN'][:,index]=blocks['undivided' if stage=='prefix' else stage]/cfg['sample_interval']
    for k in range(1,steps//2+1):
        on=bool(noise and 2*k<=stop);xi=rng.standard_normal(zeros.shape) if on else zeros;zeta=temporal.standard_normal(zeros.shape) if on else zeros
        eta=branch.standard_normal(zeros.shape) if on and 2*k>event else zeros;eta_zeta=branch_temporal.standard_normal(zeros.shape) if on and 2*k>event else zeros
        fine_xi=[(xi+zeta)/np.sqrt(2),(xi-zeta)/np.sqrt(2)] if on else [zeros,zeros]
        fine_eta=[(eta+eta_zeta)/np.sqrt(2),(eta-eta_zeta)/np.sqrt(2)] if on and div is not None else [zeros,zeros]
        for sub in range(2):
            tick=2*k-1+sub;old={};used={}
            for arm,systems in [('undivided',undiv)]+([('divided',div)] if div is not None else []):
                actual=fine_xi[sub] if arm=='undivided' else daughter_draws(fine_xi[sub],fine_eta[sub],cfg['daughter_fractions'])
                old[arm]=[systems[0].x,systems[0].F];systems[0].step(h,actual,on);blocks[arm][0]+=h*systems[0].x[...,:2];used[arm]=[actual]
                if sub==1:
                    actual_coarse=xi if arm=='undivided' else daughter_draws(xi,eta,cfg['daughter_fractions'])
                    old[arm]+=[systems[1].x,systems[1].F];systems[1].step(2*h,actual_coarse,on);blocks[arm][1]+=2*h*systems[1].x[...,:2];used[arm].append(actual_coarse)
                if any(0<=m-tick<window for m in marks):
                    averages[arm][0]+=h*systems[0].x[...,:2]
                    if sub==1:averages[arm][1]+=2*h*systems[1].x[...,:2]
            if tick in marks:
                ti=marks[tick]
                for arm in ARMS:
                    out[arm+'_window_GN'][:,ti]=averages[arm]/cfg['readout_window'];averages[arm].fill(0.)
                    out[arm+'_old_state'][:,ti]=np.stack([old[arm][0],old[arm][2]]);out[arm+'_old_ligand'][:,ti]=np.stack([old[arm][1],old[arm][3]]);out[arm+'_last_xi'][:,ti]=np.stack(used[arm])
                out['coarse_xi'][ti]=xi;out['temporal_bridge'][ti]=zeta;out['branch_xi'][ti]=eta;out['branch_temporal_bridge'][ti]=eta_zeta;out['last_noise_on'][:,ti]=on
            if tick%sample==0:
                if tick<=event:save_sample('prefix',tick//sample-1,undiv)
                else:
                    index=(tick-event)//sample-1;save_sample('undivided',index,undiv);save_sample('divided',index,div)
                for v in blocks.values():v.fill(0.)
                if progress and tick%(5*sample)==0:progress(tick*h)
            if tick==event:
                out['event_old_state']=np.stack([old['undivided'][0],old['undivided'][2]]);out['event_old_ligand']=np.stack([old['undivided'][1],old['undivided'][3]]);out['event_last_xi']=np.stack(used['undivided']);out['event_coarse_xi']=xi.copy();out['event_temporal_bridge']=zeta.copy()
                div=[s.fork() for s in undiv]
                for label,systems in [('before',undiv),('after',div)]:
                    for field,attribute in [('state','x'),('F','F'),('integral_GN','integral_GN'),('P','P'),('D','D')]:out['event_'+label+'_'+field]=np.stack([getattr(s,attribute) for s in systems])
                for field in ARRAY_STATS+SCALAR_STATS+CLASS_STATS+CLASS_META:out['prefix_'+field]=np.stack([getattr(s,field) for s in undiv])
                for s in undiv:s.reset_classes()
                blocks['divided']=np.zeros((2,P,2*N,2));averages['divided']=np.zeros((2,P,2*N,2))
    length=round(cfg['readout_window']/cfg['sample_interval']);out['pre_window_GN']=out['prefix_block_GN'][:,-length:].mean(1)
    for arm,systems in [('undivided',undiv),('divided',div)]:
        for field in ARRAY_STATS+SCALAR_STATS+CLASS_STATS+CLASS_META:out[arm+'_'+field]=np.stack([getattr(s,field) for s in systems])
    return out


class Equations:
    """Unreduced local augmented state GNRE4n,F_n,integralGN2n,P,D."""
    def __init__(self,cfg,capacities):
        self.cfg=cfg;self.V=np.asarray(capacities,float);self.n=len(self.V);self.cell=TristableCircuit(cfg['parameters'],cfg['initial_ligand']);self.geometry=ring_geometry(self.V,cfg['diffusivity']);self.L=self.geometry['laplacian']
    def evaluate(self,y,jacobian=False):
        n=self.n;p=self.cfg['parameters'];l=self.cfg['ligand_parameters'];x=y[:4*n].reshape(n,4);F=y[4*n:5*n];dtype=np.result_type(y,float);result=np.zeros(7*n+2,dtype=dtype)
        pg,dg,pn,dn,pr,dr,de=cell_terms(p,*x.T,F);result[:4*n]=np.stack([pg-dg,pn-dn,pr-dr,de],-1).ravel()
        q=ligand_production(l,x[:,1]);result[4*n:5*n]=q-l['kdf']*F+conservative_flow(F,self.V,self.geometry['edge_conductances']);result[5*n:7*n]=x[:,:2].ravel();result[-2:]=np.dot(self.V,q),l['kdf']*np.dot(self.V,F)
        if not jacobian:return result
        J=np.zeros((7*n+2,7*n+2),dtype=dtype)
        for i in range(n):
            sl=slice(4*i,4*i+4);J[sl,sl]=self.cell.jacobian(x[i],F[i]);J[sl,4*n+i]=self.cell.signal_derivative(x[i],F[i]);J[5*n+2*i,4*i]=1.;J[5*n+2*i+1,4*i+1]=1.
        qp=l['vsf']*_hill_derivative(x[:,1],l['Kaf'],l['z']);J[4*n:5*n,4*n:5*n]=self.L-l['kdf']*np.eye(n)
        J[4*n+np.arange(n),1+4*np.arange(n)]=qp;J[-2,1+4*np.arange(n)]=self.V*qp;J[-1,4*n:5*n]=l['kdf']*self.V
        return result,J

def lift_augmented(y,fractions):
    n=(len(y)-2)//7;x=y[:4*n].reshape(n,4);F=y[4*n:5*n];I=y[5*n:7*n].reshape(n,2)
    return np.r_[np.repeat(x,2,axis=0).ravel(),np.repeat(F,2),np.repeat(I,2,axis=0).ravel(),y[-2:]]

def reference(cfg,initial,pi,arm,method):
    n=cfg['cells'];V=np.ones(n);eq=Equations(cfg,V);y0=np.r_[initial['x'][pi].ravel(),initial['F'][pi],np.zeros(2*n+2)];event=cfg['division_time'];end=cfg['duration'];sample=cfg['sample_interval'];opts=dict(method=method,rtol=cfg['references']['rtol'],atol=cfg['references']['atol'],dense_output=True)
    prefix=solve_ivp(lambda t,y:eq.evaluate(y),(0.,event),y0,jac=lambda t,y:eq.evaluate(y,True)[1],**opts)
    before=prefix.y[:,-1];after=lift_augmented(before,cfg['daughter_fractions']) if arm=='divided' else before.copy();postV=np.tile(cfg['daughter_fractions'],n) if arm=='divided' else V;posteq=Equations(cfg,postV)
    post=solve_ivp(lambda t,y:posteq.evaluate(y),(event,end),after,jac=lambda t,y:posteq.evaluate(y,True)[1],**opts) if prefix.success and prefix.t[-1]==event else None
    prefix_reached=bool(prefix.t[-1]==event);post_reached=bool(post is not None and post.t[-1]==end);success=bool(prefix.success and post is not None and post.success and prefix_reached and post_reached);pt=np.arange(round(event/sample)+1)*sample;qt=event+np.arange(round((end-event)/sample)+1)*sample
    prefix_samples=prefix.sol(pt).T if prefix.success and prefix_reached else np.empty((0,len(y0)));post_samples=post.sol(qt).T if success else np.empty((0,len(after)))
    if len(prefix_samples):prefix_samples[0]=y0;prefix_samples[-1]=before
    if len(post_samples):post_samples[0]=after;post_samples[-1]=post.y[:,-1]
    return dict(population_id=pi,arm=arm,method=method,success=success,prefix_success=bool(prefix.success),post_success=bool(post is not None and post.success),prefix_reached_end=prefix_reached,post_reached_end=post_reached,message=prefix.message+'; '+(post.message if post is not None else 'prefix failed'),prefix_times=pt.tolist(),prefix_state=prefix_samples.tolist(),post_times=qt.tolist(),post_state=post_samples.tolist(),event_before=before.tolist(),event_after=after.tolist(),prefix_internal_times=prefix.t.tolist(),prefix_internal_state=prefix.y.T.tolist(),post_internal_times=post.t.tolist() if post is not None else [],post_internal_state=post.y.T.tolist() if post is not None else [],evaluations=int(prefix.nfev+(post.nfev if post is not None else 0)))
