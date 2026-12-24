"""Memory-bounded workspace for large 144³ waves with unmodulated adhesion."""
import ctypes
from functools import lru_cache
import hashlib
import os
from pathlib import Path
import subprocess
from types import FunctionType

import numpy as np
import torch

from embryo.optimized_mature_gpu import fast_geometry
from embryo.proliferation_memory_gpu import WORKSPACE
from . import zygote_granddaughter_moving as W

TILE = 4
BACKEND = 'granddaughter-streamed-geometric-workspace-v1'


@lru_cache(maxsize=1)
def provenance():
    path = Path(__file__)
    return dict(backend=BACKEND, parent=W.provenance(),
                sources={p.name:W.M.B.sha(p) for p in (path,path.with_suffix('.cu'))})


@lru_cache(maxsize=1)
def library():
    source = Path(__file__).with_suffix('.cu')
    flags = ['-O3','-std=c++17','-arch=sm_61','--fmad=false','--ftz=false',
             '--prec-div=true','--prec-sqrt=true','-ccbin','/usr/bin/g++-12','-shared','-Xcompiler','-fPIC']
    key = hashlib.sha256(source.read_bytes()+repr(flags).encode()+subprocess.check_output(['nvcc','--version'])).hexdigest()[:20]
    cache = W.M.B.REPO/'outputs/cuda-kernel-cache'
    cache.mkdir(parents=True,exist_ok=True)
    binary = cache/f'granddaughter-workspace-{key}.so'
    if not binary.exists():
        tmp = binary.with_suffix(f'.{os.getpid()}.tmp.so')
        subprocess.run(['nvcc',*flags,str(source),'-o',str(tmp)],check=True)
        tmp.replace(binary)
    lib = ctypes.CDLL(str(binary))
    ptr, integer = ctypes.c_void_p, ctypes.c_int
    lib.workspace_summary.argtypes = [ptr]*6 + [integer,integer,ptr]
    lib.workspace_expand.argtypes = [ptr]*5 + [integer,integer,ctypes.c_double,ptr]
    for fn in (lib.workspace_summary,lib.workspace_expand):
        fn.restype = integer
    return lib


def invoke(fn, tensors, scalars):
    stream = torch.cuda.current_stream(tensors[0].device)
    result = fn(*[x.data_ptr() for x in tensors], *scalars, stream.cuda_stream)
    if result:
        raise RuntimeError(f'Workspace CUDA error {result}')


def rank2_sums(shell_sum, response, adhesion, beta):
    if beta != 0:
        raise ValueError('This workspace requires unmodulated adhesion')
    return shell_sum, adhesion


def tile_force(fn,tensors,scalars):
    fields, squares, (shell_sum, adhesion) = tensors[:3]
    quality, rounding = tensors[9], tensors[11]
    totals = torch.zeros((2,2), device=quality.device, dtype=quality.dtype)
    excluded = torch.empty_like(fields[:TILE])
    attraction = torch.empty_like(excluded, dtype=torch.float64)
    for lo in range(0,len(fields),TILE):
        sl = slice(lo,lo+TILE)
        part = fields[sl]
        count = len(part)
        ex, att = excluded[:count], attraction[:count]
        invoke(library().workspace_expand,(part,squares,shell_sum,ex,att),(part[0].numel(),count,adhesion))
        args = [part,ex,att]+[t if j in (9,11) else t[:count] if j==7 else t[sl]
                              for j,t in enumerate(tensors[3:],3)]
        fn(args,(count,*scalars[1:]))
        totals[0]+=quality
        totals[1]+=rounding
    quality.copy_(totals[0])
    rounding.copy_(totals[1])


def quiet_force(tensors,scalars):
    tile_force(W.fresh.spatial_force,tensors,scalars)


def ring_force(tensors,scalars):
    tile_force(W.ring_force,tensors,scalars)


step_namespace = dict(W._candidate.__globals__, rank2_adhesion=rank2_sums,
                      spatial_force=quiet_force,ring_force=ring_force)


class CompactWave(W.Wave):
    numerical_backend = BACKEND
    step = torch.inference_mode()(FunctionType(W._candidate.__code__,step_namespace))

    def _allocate(self):
        for name in WORKSPACE:
            if hasattr(self,name):
                delattr(self,name)
        self._transport = None
        torch.cuda.empty_cache()
        self.updated = torch.empty_like(self.phi)
        self.shell = torch.empty_like(self.phi)
        self.occupied = torch.empty_like(self.phi[0])
        self.excluded = torch.empty_like(self.occupied)
        self.shell2 = torch.empty_like(self.occupied, dtype=torch.float64)
        self.gamma = torch.empty_like(self.phi[:TILE], dtype=torch.float64)
        chunks = (self.occupied.numel()+255)//256
        self.partial = self.shell2.new_empty((len(self.ids),8,chunks))
        self.union_partial = self.shell2.new_empty((10,chunks))
        self.geometry = self.shell2.new_empty((len(self.ids),7))
        self.quality = torch.zeros(2,device=self.device,dtype=torch.int32)

    def refresh(self):
        # Occupancy is needed only between refresh and the next force update.
        self.h = self.updated
        invoke(library().workspace_summary, (self.phi,self.h,self.shell,self.occupied,self.excluded,self.shell2),
               (self.occupied.numel(),len(self.ids)))
        fast_geometry(self)
        self._transport = None

    def matrices(self):
        if self._transport is None:
            self._transport = super().matrices()
        return self._transport

    def _complete_division(self,*args,**kwargs):
        # The parent only reads the completed contact matrix before replacing
        # the row. Release the cell-by-voxel shell before the carry reallocation.
        self.matrices()
        del self.shell
        return super()._complete_division(*args,**kwargs)

    def checkpoint(self,path):
        fn=W.M.memory.MemoryProliferationGpu.checkpoint
        FunctionType(fn.__code__,dict(fn.__globals__,BACKEND=BACKEND,provenance=provenance))(self,path)

    @classmethod
    def load(cls,path,case):
        with np.load(path) as z:
            tag = str(z['numerical_backend'])
        if tag == W.BACKEND:
            # Authenticate a dense checkpoint under its original schema, but
            # allocate the smaller workspace before loading its phase arrays.
            sim = W.Wave.load.__func__(_DenseReader,path,case)
            sim.__class__ = cls
            return sim
        if tag != BACKEND:
            raise ValueError('Unknown wave workspace checkpoint')
        fn=W.M.memory.MemoryProliferationGpu.restore.__func__
        sim=FunctionType(fn.__code__,dict(fn.__globals__,BACKEND=BACKEND,provenance=provenance))(cls,path,'cuda:0')
        sim.frame=W.M.cleavage_frame('oblique')
        if sim.post_spec['case']!=case:
            raise ValueError('Wrong wave case')
        return sim


class _DenseReader(CompactWave):
    numerical_backend = W.BACKEND
