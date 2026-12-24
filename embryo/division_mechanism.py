"""Restore a qualified local prefix and separate transport from noise scaling."""
from __future__ import annotations
import numpy as np
from embryo.noise_formation import cell_terms,ligand_production
from embryo.progenitor_formation import production_bounds
from embryo.growing_profile_formation import daughter_draws,ARRAY_STATS,SCALAR_STATS,CLASS_STATS,CLASS_META
from embryo.growing_local_transport import ring_geometry,conservative_flow
from embryo.division_transport_control import parent_rate_geometry,parent_rate_flow
NEW_ARMS=['geo_fixed','parent_capacity','parent_fixed']

def extract_source(data,initial):
    source=dict(x=data['event_before_state'].copy(),F=data['event_before_F'].copy(),integral_GN=data['event_before_integral_GN'].copy(),production=data['event_before_P'].copy(),degradation=data['event_before_D'].copy(),initial_total=initial['initial_total'].copy(),pre_window_GN=data['pre_window_GN'].copy(),ids=data['ids'].copy(),dt=data['dt'].copy())
    for field in ARRAY_STATS+SCALAR_STATS+CLASS_STATS+CLASS_META:source[field]=data['prefix_'+field].copy()
    return source

class Ensemble:
    def __init__(self,cfg,source,ids,ri):
        self.cfg=cfg;self.arms=cfg['new_arms'];self.A=len(self.arms);self.V=np.tile(cfg['daughter_fractions'],cfg['cells']);self.volume=self.V.sum();self.Vview=self.V[None,None,:,None];self.B=production_bounds(cfg['parameters'])
        expand=lambda a:np.broadcast_to(a,(self.A,)+a.shape).copy()
        self.x=expand(np.repeat(source['x'][ri,ids],2,axis=1));self.F=expand(np.repeat(source['F'][ri,ids],2,axis=1));self.integral_GN=expand(np.repeat(source['integral_GN'][ri,ids],2,axis=1))
        self.P=expand(source['production'][ri,ids]);self.D=expand(source['degradation'][ri,ids]);self.initial_total=source['initial_total'][ids].copy()
        for field in ARRAY_STATS:setattr(self,field,expand(source[field][ri,ids]))
        for field in SCALAR_STATS:
            value=source[field][ri];setattr(self,field,np.full(self.A,value) if field.startswith('max_') or field=='all_physical' else value.item())
        self.class_capacities=np.unique(self.V);self.class_counts=np.array([(self.V==v).sum() for v in self.class_capacities]);self.class_indices=[np.flatnonzero(self.V==v) for v in self.class_capacities]
        for field in CLASS_STATS:setattr(self,field,np.zeros((self.A,len(ids),2,4),dtype=np.int64 if 'hits' in field else float))
        for field in ['class_cell_steps','class_cell_time','class_noise_cell_steps','class_noise_cell_time']:setattr(self,field,np.zeros(2))
        self.geometry=ring_geometry(self.V,cfg['diffusivity']);self.parent_geometry=parent_rate_geometry(cfg['cells'],cfg['daughter_fractions'],cfg['diffusivity'])
        self.inverse=np.stack([(1/cfg['omega'])/self.V if cfg['arm_settings'][arm]['noise']=='capacity' else np.full(len(self.V),1/cfg['omega']) for arm in self.arms])[:,None,:]
    def step(self,dt,xi,noise_on):
        x,F=self.x,self.F;p=self.cfg['parameters'];l=self.cfg['ligand_parameters'];pg,dg,pn,dn,pr,dr,de=cell_terms(p,*np.moveaxis(x,-1,0),F);new=np.empty_like(x)
        for j,(prod,loss) in enumerate([(pg,dg),(pn,dn),(pr,dr)]):
            new[...,j]=x[...,j]+dt*(prod-loss)
            if noise_on:new[...,j]+=np.sqrt(dt*(prod+loss)*self.inverse)*xi[None,...,j]
        new[...,3]=x[...,3]+dt*de;delta=-np.minimum(new,0.);hits=new<0;delta[...,3]+=np.maximum(new[...,3]-1.,0.);hits[...,3]|=new[...,3]>1.
        self.hits+=hits.sum(-2);self.correction+=delta.sum(-2);self.upper_hits+=(new>self.B).sum(-2);self.weighted_hits+=(hits*self.Vview).sum(-2);self.weighted_correction+=(delta*self.Vview).sum(-2)
        n=len(self.V);self.steps+=1;self.cell_steps+=n;self.cell_time=self.cell_steps*dt;self.capacity_steps+=self.volume
        if noise_on:
            self.noise_hits+=hits.sum(-2);self.noise_correction+=delta.sum(-2);self.noise_weighted_hits+=(hits*self.Vview).sum(-2);self.noise_weighted_correction+=(delta*self.Vview).sum(-2);self.noise_cell_steps+=n;self.noise_cell_time=self.noise_cell_steps*dt;self.noise_capacity_steps+=self.volume
        for ci,indices in enumerate(self.class_indices):
            self.class_hits[:,:,ci]+=hits[:,:,indices].sum(-2);self.class_correction[:,:,ci]+=delta[:,:,indices].sum(-2)
            if noise_on:self.class_noise_hits[:,:,ci]+=hits[:,:,indices].sum(-2);self.class_noise_correction[:,:,ci]+=delta[:,:,indices].sum(-2)
        self.class_cell_steps+=self.class_counts;self.class_cell_time=self.class_cell_steps*dt
        if noise_on:self.class_noise_cell_steps+=self.class_counts;self.class_noise_cell_time=self.class_noise_cell_steps*dt
        np.maximum(new,0.,out=new);np.minimum(new[...,3],1.,out=new[...,3]);q=ligand_production(l,x[...,1]);source=(q*self.V).sum(-1);amount=(F*self.V).sum(-1);flow=np.empty_like(F)
        for ai,arm in enumerate(self.arms):flow[ai]=conservative_flow(F[ai],self.V,self.geometry['edge_conductances']) if self.cfg['arm_settings'][arm]['transport']=='geometric' else parent_rate_flow(F[ai],self.V,self.cfg['daughter_fractions'],self.cfg['diffusivity'])
        dF=q-l['kdf']*F+flow;self.P+=dt*source;self.D+=dt*l['kdf']*amount;self.x,self.F=new,F+dt*dF;self.integral_GN+=dt*new[...,:2]
        Q=(self.F*self.V).sum(-1);scale=np.maximum.reduce([np.broadcast_to(self.initial_total,self.P.shape),abs(self.P),abs(self.D)]);self.max_budget=np.maximum(self.max_budget,(abs(Q-self.initial_total-self.P+self.D)/scale).max(-1));self.max_transport=np.maximum(self.max_transport,(abs((flow*self.V).sum(-1))/np.maximum(1.,(abs(flow)*self.V).sum(-1))).max(-1));self.max_shared=np.maximum(self.max_shared,np.ptp(self.F,axis=-1).max(-1))
        self.all_physical &= np.isfinite(new).all((1,2,3))&np.isfinite(self.F).all((1,2))&(new>=0).all((1,2,3))&(self.F>=0).all((1,2))&(new[...,3]<=1).all((1,2))
        if not self.all_physical.all():raise FloatingPointError('Nonphysical division mechanism state')

def validate(cfg):
    h=cfg['fine_step'];clocks=[cfg['division_time'],cfg['noise_stop'],cfg['duration'],cfg['sample_interval'],cfg['readout_window'],*cfg['readout_times']]
    if cfg['new_arms']!=NEW_ARMS or cfg['coarse_factor']!=2 or h<=0 or any(not np.isclose(t/(2*h),round(t/(2*h)),rtol=0,atol=1e-10) for t in clocks):raise ValueError('Declared arms and aligned clocks required')
    if cfg['daughter_fractions']!=[.45,.55] or not(0<cfg['division_time']<cfg['noise_stop']<cfg['duration']) or any(t-cfg['readout_window']<cfg['division_time'] for t in cfg['readout_times']):raise ValueError('Declared conservative division and post-event windows required')
    if any(cfg['arm_settings'][a]['transport'] not in ['geometric','parent_rate'] or cfg['arm_settings'][a]['noise'] not in ['capacity','unit'] for a in cfg['new_arms']):raise ValueError('Declared transport/noise settings required')

def simulate(cfg,source,batch,progress=None,noise=True):
    validate(cfg)
    h=cfg['fine_step'];event=round(cfg['division_time']/h);end=round(cfg['duration']/h);stop=round(cfg['noise_stop']/h);sample=round(cfg['sample_interval']/h);window=round(cfg['readout_window']/h);marks={round(t/h):i for i,t in enumerate(cfg['readout_times'])};ids=batch['ids'];P=len(ids);A=len(NEW_ARMS);N=cfg['cells'];T=len(marks);S=(end-event)//sample
    systems=[Ensemble(cfg,source,ids,ri) for ri in range(2)];out=dict(ids=np.asarray(ids),dt=np.array([h,2*h]),times=cfg['division_time']+np.arange(1,S+1)*cfg['sample_interval'],capacities=np.tile(cfg['daughter_fractions'],N),family=np.repeat(np.arange(N),2))
    for field,tail in [('state',(2*N,4)),('ligand',(2*N,)),('block_GN',(2*N,2)),('integral_GN',(2*N,2)),('production',()),('degradation',())]:out[field]=np.empty((2,S,A,P)+tail)
    for field,tail in [('window_GN',(2*N,2)),('old_state',(2*N,4)),('old_ligand',(2*N,))]:out[field]=np.empty((2,T,A,P)+tail)
    out['last_xi']=np.empty((2,T,P,2*N,3));out['last_noise_on']=np.empty((2,T),bool)
    out['first_state']=np.empty((2,A,P,2*N,4));out['first_ligand']=np.empty((2,A,P,2*N));out['first_xi']=np.empty((2,P,2*N,3));out['first_production']=np.empty((2,A,P));out['first_degradation']=np.empty((2,A,P))
    for field in ['coarse_xi','temporal_bridge','branch_xi','branch_temporal_bridge']:out[field]=np.empty((T,P,N,3))
    for field,attribute in [('state','x'),('F','F'),('integral_GN','integral_GN'),('P','P'),('D','D')]:out['event_after_'+field]=np.stack([getattr(s,attribute) for s in systems])
    rngs=[np.random.Generator(np.random.PCG64(batch[k])) for k in ['noise_seed','bridge_seed','branch_seed','branch_bridge_seed']];zeros=np.zeros((P,N,3));xi=zeta=zeros
    if noise:
        for _ in range(event//2):xi=rngs[0].standard_normal(zeros.shape);zeta=rngs[1].standard_normal(zeros.shape)
    out['resume_coarse_xi']=xi.copy();out['resume_temporal_bridge']=zeta.copy();blocks=np.zeros((2,A,P,2*N,2));averages=blocks.copy()
    for k in range(event//2+1,end//2+1):
        on=bool(noise and 2*k<=stop);xi,zeta,eta,bridge=[r.standard_normal(zeros.shape) for r in rngs] if on else [zeros]*4
        fine=[daughter_draws((xi+zeta)/np.sqrt(2),(eta+bridge)/np.sqrt(2),cfg['daughter_fractions']),daughter_draws((xi-zeta)/np.sqrt(2),(eta-bridge)/np.sqrt(2),cfg['daughter_fractions'])] if on else [np.zeros((P,2*N,3))]*2
        coarse=daughter_draws(xi,eta,cfg['daughter_fractions']) if on else fine[0]
        for sub in range(2):
            tick=2*k-1+sub;old=[systems[0].x,systems[0].F];systems[0].step(h,fine[sub],on);blocks[0]+=h*systems[0].x[...,:2]
            if sub==1:old.extend([systems[1].x,systems[1].F]);systems[1].step(2*h,coarse,on);blocks[1]+=2*h*systems[1].x[...,:2]
            if tick==event+1:
                out['first_state'][0]=systems[0].x;out['first_ligand'][0]=systems[0].F;out['first_xi'][0]=fine[sub];out['first_production'][0]=systems[0].P;out['first_degradation'][0]=systems[0].D
            if tick==event+2:
                out['first_state'][1]=systems[1].x;out['first_ligand'][1]=systems[1].F;out['first_xi'][1]=coarse;out['first_production'][1]=systems[1].P;out['first_degradation'][1]=systems[1].D
            if any(0<=m-tick<window for m in marks):
                averages[0]+=h*systems[0].x[...,:2]
                if sub==1:averages[1]+=2*h*systems[1].x[...,:2]
            if tick in marks:
                ti=marks[tick];out['window_GN'][:,ti]=averages/cfg['readout_window'];averages.fill(0.);out['old_state'][:,ti]=np.stack([old[0],old[2]]);out['old_ligand'][:,ti]=np.stack([old[1],old[3]]);out['last_xi'][:,ti]=np.stack([fine[sub],coarse]);out['last_noise_on'][:,ti]=on
                for name,value in zip(['coarse_xi','temporal_bridge','branch_xi','branch_temporal_bridge'],[xi,zeta,eta,bridge]):out[name][ti]=value
            if tick%sample==0:
                index=(tick-event)//sample-1
                for ri,s in enumerate(systems):
                    for field,attr in [('state','x'),('ligand','F'),('integral_GN','integral_GN'),('production','P'),('degradation','D')]:out[field][ri,index]=getattr(s,attr)
                out['block_GN'][:,index]=blocks/cfg['sample_interval'];blocks.fill(0.)
                if progress and tick%(5*sample)==0:progress(tick*h)
    for field in ARRAY_STATS+CLASS_STATS+CLASS_META:out[field]=np.stack([getattr(s,field) for s in systems])
    for field in SCALAR_STATS:out[field]=np.stack([np.broadcast_to(getattr(s,field),(A,)).copy() for s in systems])
    return out
