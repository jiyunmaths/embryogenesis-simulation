"""Opt-in regulatory material feedback during one-generation development.

Original backends remain unchanged. Legacy GM is an inert diagnostic passenger:
polarity uses unit chemical drive, and material coefficients read regulatory N.
No checkpoint format is implied by this experimental adapter.
"""
import math
import numpy as np
import torch

from .regulatory_online_gpu import OnlineRegulatoryInheritanceGpu
from .inheritance_gpu import spatial_force
from .development_gpu import chemical, call, ring_force, project_phase, torch_scale
from .gpu_precision_control import force as original_force


def response_coefficients(N, n_star, base_tension, base_adhesion, cg, ca, ramp=1.):
    values=(n_star,base_tension,base_adhesion,cg,ca,ramp)
    if (not all(math.isfinite(float(x)) for x in values) or min(values[:3])<=0
            or not 0<=cg<1 or not 0<=ca<1 or not 0<=ramp<=1):
        raise ValueError('Positive bases and bounded nonnegative feedback contrasts required')
    if N.ndim!=1 or N.dtype!=torch.float64 or not bool(torch.isfinite(N).all() & (N>0).all()):
        raise ValueError('Positive finite float64 N vector required')
    response=torch.tanh(torch.log(N/n_star))
    tension=torch.full_like(N,base_tension)*(1+ramp*cg*response)
    adhesion=torch.full((len(N),len(N)),base_adhesion,dtype=N.dtype,device=N.device)
    adhesion*=1+ramp*ca*response[:,None]*response[None,:]
    adhesion.fill_diagonal_(0.)
    return tension,adhesion,response


def ramp_at(time,origin,duration):
    if not math.isfinite(duration) or duration<=0: raise ValueError('Positive ramp duration required')
    s=min(1.,max(0.,(time-origin)/duration))
    return s*s*(3-2*s)


class RegulatoryFeedbackGpu(OnlineRegulatoryInheritanceGpu):
    def attach_feedback(self, spec, *, original_spatial=False):
        if not hasattr(self,'regulatory') or hasattr(self,'feedback_spec'):
            raise ValueError('Attach regulation once before declaring feedback')
        s=dict(spec)
        if set(s)!={'cg','ca','chi','n_star','origin','ramp_duration'}:
            raise ValueError('Explicit material/polarity feedback specification required')
        if not all(math.isfinite(float(x)) for x in s.values()) or not 0<=s['chi']<1:
            raise ValueError('Invalid polarity contrast or specification')
        if (s['cg'] or s['ca']) and len(self.regulatory.amounts[2])!=1:
            raise ValueError('A feedback trajectory must have exactly one driving preparation')
        response_coefficients(self.regulatory.concentrations(2)[0,0],s['n_star'],
                              self.config.surface_tension,self.config.adhesion,s['cg'],s['ca'])
        ramp_at(self.time,s['origin'],s['ramp_duration'])
        if self.config.division_orientation!='shape': raise ValueError('This study requires shape-directed cleavage')
        self.feedback_spec=s; self.original_spatial=bool(original_spatial)

    def coefficients(self):
        s=self.feedback_spec
        factor=ramp_at(self.time,s['origin'],s['ramp_duration'])
        tension,adhesion,response=response_coefficients(self.regulatory.concentrations(2)[0,0],
              s['n_star'],self.config.surface_tension,self.config.adhesion,s['cg'],s['ca'],factor)
        return tension,adhesion,factor*s['chi'],response

    @torch.inference_mode()
    def step(self):
        if not hasattr(self,'feedback_spec'): raise ValueError('Declare feedback before stepping')
        self.validate_capabilities()
        c=self.config
        _,delta,normalized,_=self.matrices()
        u,e=chemical.TorchStepper(delta,c.dt,c.signal_beta,c.signal_da,c.signal_dh)(
            torch.stack((self.activator,self.inhibitor)),self.chemical_correction)
        self.activator,self.inhibitor=u; self.chemical_correction=e
        if c.polarity_enabled:
            p=torch.empty_like(self.polarity)
            aligned=(normalized@self.polarity).contiguous()
            call('gpu_polarity',[self.polarity,self.geometry[:,4:].contiguous(),
                                torch.ones_like(self.activator),aligned,p],
                 (len(self.ids),c.dt,c.polarity_rate,c.polarity_alignment,c.polarity_decay))
            self.polarity=p
        tensions,adhesion,contrast,_=self.coefficients()
        attraction=(adhesion@self.shell2.flatten(1)).reshape(self.phi.shape)
        old=self.geometry[:,0].clone()
        vf=c.volume_stiffness*(self.target-old)/self.target
        before=(u*old).sum(1)
        tensors=[self.phi,self.excluded,attraction,self.geometry[:,1:4].contiguous(),
                 self.polarity,tensions,vf,self.gamma,self.updated,self.quality,self.phase_carry,self.rounding]
        if self.host.divisions:
            events=np.zeros((len(self.ids),7))
            for i,cell in enumerate(self.ids):
                event=self.host.divisions.get(int(cell))
                if event is not None:
                    progress=np.clip((self.time-event['start'])/c.cytokinesis_duration,0,1)
                    events[i]=[1,*event['axis'],event['offset'],event['radius'],progress**2*(3-2*progress)]
            ring_force(tensors+[torch.as_tensor(events,device=self.device)],
                       (len(self.ids),c.grid,self.dx,c.extent,c.interface_width,contrast,c.repulsion,c.dt,c.ring_strength))
        else:
            fn=original_force if self.original_spatial else spatial_force
            fn(tensors,(len(self.ids),c.grid,1,self.dx,c.extent,c.interface_width,contrast,c.repulsion,c.dt))
        self.phi,self.updated=self.updated,self.phi
        self.clipped_fraction=float(self.quality[0])/self.phi.numel(); self.volume_projection_max=0.
        if bool(self.quality[1]) or self.clipped_fraction:
            raise FloatingPointError('Invalid/clipped regulatory-feedback mechanics update')
        for i,cell in enumerate(self.ids):
            event=self.host.divisions.get(int(cell))
            if event is not None:
                field,carry,shift=project_phase(self.phi[i],self.phase_carry[i],event['volume'],self.dx)
                self.phi[i].copy_(field); self.phase_carry[i].copy_(carry)
                self.volume_projection_max=max(self.volume_projection_max,shift)
        self.refresh()
        u,e=torch_scale(u,self.chemical_correction,old/self.geometry[:,0])
        self.activator,self.inhibitor=u; self.chemical_correction=e
        self._dilution_error=(((u*self.geometry[:,0]).sum(1)/before)-1).abs().max()
        self.step_number+=1; self.time=self.step_number*c.dt
        self._finish_divisions()
        self.host.time,self.host.step_number=self.time,self.step_number
        while len(self.ids)+len(self.host.divisions)<c.max_cells and np.any(self.host.due<=self.time):
            self.divide(int(np.argmin(self.host.due)))
        self._advance_regulation()
