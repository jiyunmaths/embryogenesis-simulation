"""Opt-in optimized mature withdrawal backend. Never selected automatically.

Qualified only for the registered six-unit, 16-cell constant-adhesion assay.
"""
import ctypes
import hashlib
import json
import os
from pathlib import Path
import subprocess
import numpy as np
import torch
from . import development_gpu as base
from .development_gpu import chemical,call,ring_force,project_phase,torch_scale
from .fresh_moving_neighbors import WithdrawalGpu

BACKEND = 'optimized-mature-withdrawal-v1'
_LIBRARY = None
FLAGS = ['-O3','-std=c++17','-arch=sm_61','--fmad=false','--ftz=false',
         '--prec-div=true','--prec-sqrt=true','-ccbin','/usr/bin/g++-12',
         '-shared','-Xcompiler','-fPIC']

def source_files():
    folder=Path(__file__).parent
    return [folder/name for name in ('optimized_mature_gpu.py','gpu_optimized_mature.cu',
        'gpu_precision_kernels.cu','gpu_kernels.cu','cuda_spatial_bench.cu','cuda_mechanics.cu',
        'development_gpu.py','fresh_moving_neighbors.py','compensated_chemistry.py','compensated_moving.py','gpu_backend.py')]

def file_hash(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def library():
    global _LIBRARY
    if _LIBRARY is None:
        source=Path(__file__).with_name('gpu_optimized_mature.cu')
        compiler=subprocess.check_output(['nvcc','--version'])
        key=hashlib.sha256(b''.join(p.read_bytes() for p in source_files())+repr(FLAGS).encode()+compiler).hexdigest()[:20]
        folder=source.parent.parent/'output/kernel-cache/optimized-mature';folder.mkdir(parents=True,exist_ok=True)
        binary=folder/f'{key}.so'
        if not binary.exists():
            tmp=binary.with_suffix(f'.{os.getpid()}.tmp.so')
            subprocess.run(['nvcc',*FLAGS,str(source),'-lcublas','-o',str(tmp)],check=True);tmp.replace(binary)
        lib=ctypes.CDLL(str(binary));ptr,integer,real=ctypes.c_void_p,ctypes.c_int,ctypes.c_double
        lib.attraction.argtypes=[ptr,ptr,ctypes.c_long,real,ptr,integer];lib.attraction.restype=integer
        lib.fast_geometry.argtypes=[ptr]*6+[integer]*2+[real]*2+[ptr,integer];lib.fast_geometry.restype=integer
        lib.fast_force.argtypes=[ptr]*12+[integer]*3+[real]*6+[ptr,integer];lib.fast_force.restype=integer
        lib.binary_path=str(binary);_LIBRARY=lib
    return _LIBRARY

def provenance():
    return dict(backend=BACKEND,sources={p.name:file_hash(p) for p in source_files()},
                binary_sha256=file_hash(library().binary_path),flags=FLAGS)

def validate_host(host):
    c=host.config
    if len(host.ids)!=16 or c.max_cells!=16 or host.divisions:
        raise ValueError('Optimized backend requires 16 mature cells and disabled further division')
    if c.feedback and c.fate_adhesion!=0:
        raise ValueError('Optimized backend requires constant adhesion')

def attraction_sum(shell,adhesion):
    if shell.shape[0]!=16 or shell.dtype!=torch.float64 or not shell.is_cuda or not shell.is_contiguous():raise ValueError('16 float64 contiguous cell fields required')
    out=torch.empty_like(shell)
    code=library().attraction(shell.data_ptr(),out.data_ptr(),shell[0].numel(),adhesion,torch.cuda.current_stream(shell.device).cuda_stream,shell.device.index)
    if code:raise RuntimeError('CUDA attraction error '+str(code))
    return out

def fast_force(tensors,scalars):
    if len(tensors)!=12 or len(scalars)!=9:raise ValueError('Wrong force argument count')
    cells,n,carry=scalars[:3];field=(cells,n,n,n)
    kinds=(torch.float32,torch.float32,torch.float64,torch.float64,torch.float64,torch.float64,
           torch.float64,torch.float64,torch.float32,torch.int32,torch.float64,torch.int32)
    shapes=(field,field,field,(cells,3),(cells,3),(cells,),(cells,),field,field,(2,),field,(2,))
    if cells!=16 or carry!=1 or any(t.dtype!=k or tuple(t.shape)!=shape for t,k,shape in zip(tensors,kinds,shapes)):
        raise ValueError('Invalid optimized force dtype, shape or carry flag')
    device=tensors[0].device
    if any(not t.is_cuda or not t.is_contiguous() or t.device!=device for t in tensors):raise ValueError('Invalid candidate force buffers')
    code=library().fast_force(*[t.data_ptr() for t in tensors],*scalars,torch.cuda.current_stream(device).cuda_stream,device.index)
    if code:raise RuntimeError('Fast force failed')

def fast_geometry(sim):
    tensors=[sim.phi,sim.h,sim.shell,sim.occupied,sim.partial,sim.geometry]
    code=library().fast_geometry(*[t.data_ptr() for t in tensors],len(sim.ids),sim.config.grid,sim.dx,sim.config.extent,torch.cuda.current_stream(sim.device).cuda_stream,sim.device.index)
    if code:raise RuntimeError('Fast geometry failed')


class OptimizedWithdrawalGpu(WithdrawalGpu):
    numerical_backend = BACKEND

    def __init__(self,host,device='cuda:0',*,_restore=False):
        if not _restore:raise ValueError('Use explicit from_baseline conversion or optimized restore')
        validate_host(host)
        super().__init__(host,device,_restore=True)

    def validate_capabilities(self):
        validate_host(self.host)
        if len(self.ids)!=16:raise ValueError('Cell count changed')

    def divide(self,*args,**kwargs):
        raise ValueError('Division is unsupported by optimized mature backend')

    def refresh(self):
        base.call('gpu_arrays',[self.phi,self.h,self.shell,self.shell2,self.occupied,self.excluded],(len(self.ids),self.config.grid))
        fast_geometry(self)

    @classmethod
    def from_baseline(cls,path,device='cuda:0'):
        """Explicit method transition; preserve all corrections and source provenance."""
        with np.load(path,allow_pickle=False) as z:
            if 'numerical_backend' in z:raise ValueError('Expected original-backend checkpoint')
        sim=super().restore(path,device)
        sim.backend_origin=dict(source_sha256=file_hash(path),source_backend=base.METHOD)
        return sim

    def checkpoint(self,path):
        self.validate_capabilities()
        path=Path(path);tmp=path.with_name(path.stem+'.optimized.tmp.npz')
        super().checkpoint(tmp)
        with np.load(tmp,allow_pickle=False) as z:data={k:z[k] for k in z.files}
        data.update(numerical_backend=np.array(BACKEND),backend_provenance=np.array(json.dumps(provenance())),
                    backend_origin=np.array(json.dumps(self.backend_origin)))
        np.savez_compressed(tmp,**data);tmp.replace(path)

    @classmethod
    def restore(cls,path,device='cuda:0'):
        with np.load(path,allow_pickle=False) as z:
            if str(z.get('numerical_backend',''))!=BACKEND:raise ValueError('Use from_baseline for explicit conversion')
            if json.loads(str(z['backend_provenance']))!=provenance():raise ValueError('Optimized backend provenance mismatch')
            origin=json.loads(str(z['backend_origin']))
        sim=super().restore(path,device);sim.backend_origin=origin;return sim

    @torch.inference_mode()
    def step(self):
        self.validate_capabilities()
        c=self.config;_,delta,normalized,_=self.matrices()
        u,e=chemical.TorchStepper(delta,c.dt,c.signal_beta,c.signal_da,c.signal_dh)(torch.stack((self.activator,self.inhibitor)),self.chemical_correction)
        self.activator,self.inhibitor=u;self.chemical_correction=e
        if c.polarity_enabled:
            p=torch.empty_like(self.polarity);aligned=(normalized@self.polarity).contiguous()
            call('gpu_polarity',[self.polarity,self.geometry[:,4:].contiguous(),self.activator,aligned,p],
                 (len(self.ids),c.dt,c.polarity_rate,c.polarity_alignment,c.polarity_decay));self.polarity=p
        response=torch.tanh(self.activator-1)
        tensions=torch.full_like(self.activator,c.surface_tension);adhesion=torch.full_like(delta,c.adhesion)
        if c.feedback:
            tensions*=1+c.fate_tension*response;adhesion*=1+c.fate_adhesion*response[:,None]*response[None,:]
        adhesion.fill_diagonal_(0);attraction=attraction_sum(self.shell2,c.adhesion)
        old=self.geometry[:,0].clone();centers=self.geometry[:,1:4].contiguous();vf=c.volume_stiffness*(self.target-old)/self.target
        before=(u*old).sum(1);contrast=c.polarity_tension if c.feedback and c.polarity_enabled else 0.
        tensors=[self.phi,self.excluded,attraction,centers,self.polarity,tensions,vf,self.gamma,self.updated,self.quality,self.phase_carry,self.rounding]
        if self.host.divisions:
            events=np.zeros((len(self.ids),7))
            for i,cell in enumerate(self.ids):
                ev=self.host.divisions.get(int(cell))
                if ev is not None:
                    progress=np.clip((self.time-ev['start'])/c.cytokinesis_duration,0,1);ramp=progress**2*(3-2*progress)
                    events[i]=[1,*ev['axis'],ev['offset'],ev['radius'],ramp]
            packed=torch.as_tensor(events,device=self.device)
            ring_force(tensors+[packed],(len(self.ids),c.grid,self.dx,c.extent,c.interface_width,contrast,c.repulsion,c.dt,c.ring_strength))
        else:
            fast_force(tensors,(len(self.ids),c.grid,1,self.dx,c.extent,c.interface_width,contrast,c.repulsion,c.dt))
        self.phi,self.updated=self.updated,self.phi
        self.clipped_fraction=float(self.quality[0])/self.phi.numel();self.volume_projection_max=0.
        if bool(self.quality[1]):raise FloatingPointError('Nonfinite developmental force')
        if self.clipped_fraction:raise FloatingPointError('Developmental force clipped; preserve failure and refine')
        for i,cell in enumerate(self.ids):
            ev=self.host.divisions.get(int(cell))
            if ev is not None:
                field,carry,shift=project_phase(self.phi[i],self.phase_carry[i],ev['volume'],self.dx)
                self.phi[i].copy_(field);self.phase_carry[i].copy_(carry);self.volume_projection_max=max(self.volume_projection_max,shift)
        self.refresh();u,e=torch_scale(u,self.chemical_correction,old/self.geometry[:,0])
        self.activator,self.inhibitor=u;self.chemical_correction=e
        self._dilution_error=(((u*self.geometry[:,0]).sum(1)/before)-1).abs().max()
        self.step_number+=1;self.time=self.step_number*c.dt;self._finish_divisions()
        self.host.time,self.host.step_number=self.time,self.step_number
        while len(self.ids)+len(self.host.divisions)<c.max_cells and np.any(self.host.due<=self.time):self.divide(int(np.argmin(self.host.due)))
