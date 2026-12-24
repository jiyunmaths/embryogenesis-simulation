"""Isolated candidates. No production monkeypatch or automatic adoption."""
import ctypes
import hashlib
import inspect
import json
from pathlib import Path
import subprocess
from types import FunctionType

import numpy as np
import torch
from embryo.proliferation_memory_gpu import MemoryProliferationGpu
from embryo import proliferation_memory_gpu as original
from embryo.development_gpu import chemical, call, ring_force, project_phase, torch_scale
from embryo.proliferation_gpu import spatial_force
from embryo.gpu_precision_control import force as original_force
from embryo.regulatory_feedback_gpu import ramp_at

HERE=Path(__file__).resolve().parent
BACKEND='benchmark-development-rank2-batched-projection-v1'
FLAGS=['-O3','-std=c++17','-arch=sm_61','--fmad=false','--ftz=false',
       '--prec-div=true','--prec-sqrt=true','-ccbin','/usr/bin/g++-12',
       '-shared','-Xcompiler','-fPIC']
_LIBRARY=None

def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()

def provenance():
    return dict(backend=BACKEND,parent=original.provenance(),
        files={p.name:sha(p) for p in (HERE/'candidate.py',HERE/'kernels.cu')},flags=FLAGS)

def library():
    global _LIBRARY
    if _LIBRARY is None:
        source=HERE/'kernels.cu'
        key=hashlib.sha256(source.read_bytes()+repr(FLAGS).encode()).hexdigest()[:20]
        path=HERE/f'kernels-{key}.so'
        if not path.exists():subprocess.run(['nvcc',*FLAGS,str(source),'-o',str(path)],check=True)
        lib=ctypes.CDLL(str(path));ptr=ctypes.c_void_p;integer=ctypes.c_int;real=ctypes.c_double;long=ctypes.c_long
        lib.rank2.argtypes=[ptr]*3+[long,integer,real,real,ptr,integer]
        lib.projection_iteration.argtypes=[ptr]*7+[long,integer,integer,real,ptr,integer]
        lib.projection_finish.argtypes=[ptr]*4+[long,integer,ptr,integer]
        for name in ('rank2','projection_iteration','projection_finish'):getattr(lib,name).restype=integer
        lib.binary_path=str(path);_LIBRARY=lib
    return _LIBRARY

def invoke(name,tensors,scalars):
    device=tensors[0].device
    code=getattr(library(),name)(*[x.data_ptr() for x in tensors],*scalars,
          torch.cuda.current_stream(device).cuda_stream,device.index)
    if code:raise RuntimeError(f'{name}: CUDA error {code}')

def rank2_adhesion(shell,response,base,beta):
    if shell.dtype!=torch.float64 or response.dtype!=torch.float64 or response.shape!=(len(shell),):
        raise ValueError('Matching float64 shell and response required')
    if not shell.is_cuda or not shell.is_contiguous() or response.device!=shell.device or not response.is_contiguous():
        raise ValueError('Contiguous matching CUDA arrays required')
    out=torch.empty_like(shell)
    invoke('rank2',[shell,response,out],(shell[0].numel(),len(shell),base,beta))
    return out

def batched_projection(field,carry,indices,targets,dx):
    if not indices:return 0.
    if len(indices)!=len(set(indices)) or len(indices)!=len(targets) or min(indices)<0 or max(indices)>=len(field):
        raise ValueError('Distinct valid projection indices and matching targets required')
    if field.dtype!=torch.float32 or carry.dtype!=torch.float64 or carry.shape!=field.shape:
        raise ValueError('Float32 visible phase and float64 carry required')
    if not field.is_cuda or not field.is_contiguous() or not carry.is_contiguous() or field.device!=carry.device:
        raise ValueError('Contiguous matching CUDA phase arrays required')
    if not np.isfinite(targets).all() or min(targets)<=0 or not np.isfinite(dx) or dx<=0:
        raise ValueError('Positive finite targets and spacing required')
    device=field.device;count=len(indices);size=field[0].numel();chunks=(size+255)//256
    index=torch.tensor(indices,dtype=torch.int64,device=device)
    target=torch.tensor(targets,dtype=torch.float64,device=device)
    shifts=torch.zeros(count,dtype=torch.float64,device=device)
    status=torch.zeros(count,dtype=torch.int32,device=device)
    partial=torch.empty((count,2,chunks),dtype=torch.float64,device=device)
    for _ in range(20):
        invoke('projection_iteration',[field,carry,index,target,shifts,status,partial],(size,count,chunks,dx))
        values=status.cpu().tolist()
        if min(values)<0:raise FloatingPointError('Batched pressure projection failed')
        if min(values)>0:
            invoke('projection_finish',[field,carry,index,shifts],(size,count))
            return float(shifts.abs().max())
    raise FloatingPointError('Batched pressure projection did not converge')


class Candidate(MemoryProliferationGpu):
    numerical_backend=BACKEND
    speed_variant='combined'

    @classmethod
    def from_source(cls,path,variant):
        if variant not in ('adhesion','projection','combined'):raise ValueError(variant)
        sim=MemoryProliferationGpu.restore(path);sim.__class__=cls;sim.speed_variant=variant
        return sim

    @torch.inference_mode()
    def step(self):
        if not hasattr(self,'feedback_spec'):raise ValueError('Declare regulatory feedback before stepping')
        self.validate_capabilities();c=self.config
        _,delta,normalized,_=self.matrices()
        u,e=chemical.TorchStepper(delta,c.dt,c.signal_beta,c.signal_da,c.signal_dh)(
            torch.stack((self.activator,self.inhibitor)),self.chemical_correction)
        self.activator,self.inhibitor=u;self.chemical_correction=e
        p=torch.empty_like(self.polarity);aligned=(normalized@self.polarity).contiguous()
        call('gpu_polarity',[self.polarity,self.geometry[:,4:].contiguous(),torch.ones_like(self.activator),aligned,p],
            (len(self.ids),c.dt,c.polarity_rate,c.polarity_alignment,c.polarity_decay))
        self.polarity=p
        tensions,adhesion,contrast,response=self.coefficients()
        if self.speed_variant in ('adhesion','combined'):
            s=self.feedback_spec;factor=ramp_at(self.time,s['origin'],s['ramp_duration'])
            attraction=rank2_adhesion(self.shell2,response,c.adhesion,factor*s['ca'])
        else:attraction=(adhesion@self.shell2.flatten(1)).reshape(self.phi.shape)
        old=self.geometry[:,0].clone();vf=c.volume_stiffness*(self.target-old)/self.target
        before=(u*old).sum(1)
        tensors=[self.phi,self.excluded,attraction,self.geometry[:,1:4].contiguous(),self.polarity,
                 tensions,vf,self.gamma,self.updated,self.quality,self.phase_carry,self.rounding]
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
        self.clipped_fraction=float(self.quality[0])/self.phi.numel();self.volume_projection_max=0.
        if bool(self.quality[1]) or self.clipped_fraction:raise FloatingPointError('Invalid/clipped fresh regulatory update')
        if self.speed_variant in ('projection','combined'):
            indices=[i for i,cell in enumerate(self.ids) if int(cell) in self.host.divisions]
            targets=[self.host.divisions[int(self.ids[i])]['volume'] for i in indices]
            self.volume_projection_max=batched_projection(self.phi,self.phase_carry,indices,targets,self.dx)
        else:
            for i,cell in enumerate(self.ids):
                event=self.host.divisions.get(int(cell))
                if event is not None:
                    field,carry,shift=project_phase(self.phi[i],self.phase_carry[i],event['volume'],self.dx)
                    self.phi[i].copy_(field);self.phase_carry[i].copy_(carry)
                    self.volume_projection_max=max(self.volume_projection_max,shift)
        self.refresh()
        u,e=torch_scale(u,self.chemical_correction,old/self.geometry[:,0])
        self.activator,self.inhibitor=u;self.chemical_correction=e
        self._dilution_error=(((u*self.geometry[:,0]).sum(1)/before)-1).abs().max()
        del tensors,attraction
        self.step_number+=1;self.time=self.step_number*c.dt;self._finish_divisions()
        self.host.time,self.host.step_number=self.time,self.step_number
        while len(self.ids)+len(self.host.divisions)<c.max_cells and np.any(self.host.due<=self.time):
            self.divide(int(np.argmin(self.host.due)))
        self._advance_regulation()

    def checkpoint(self,path):
        # Copy function globals only; never patch the scientific module or its writer.
        namespace=dict(original.MemoryProliferationGpu.checkpoint.__globals__,BACKEND=BACKEND,provenance=provenance)
        def writer(destination,payload,**kwargs):
            original.write_npz(destination,dict(payload,speed_variant=np.array(self.speed_variant)),**kwargs)
        namespace['write_npz']=writer
        FunctionType(original.MemoryProliferationGpu.checkpoint.__code__,namespace)(self,path)

    @classmethod
    def restore(cls,path,device='cuda:0'):
        fn=original.MemoryProliferationGpu.restore.__func__
        namespace=dict(fn.__globals__,BACKEND=BACKEND,provenance=provenance)
        sim=FunctionType(fn.__code__,namespace)(cls,path,device)
        with np.load(path,allow_pickle=False) as z:sim.speed_variant=str(z['speed_variant'])
        if sim.speed_variant not in ('adhesion','projection','combined'):raise ValueError('Unknown candidate variant')
        return sim
