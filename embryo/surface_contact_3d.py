"""Cartesian audit of the experimental surface/contact energy, not production.

NumPy provides independent energy, gradient, and geometry diagnostics. PyTorch
owns GPU buffers and reduces volumes; custom CUDA executes Cartesian mechanics.
All phase fields and sums use float64. There is no hidden float32 rounding carry.
"""
import ctypes
import hashlib
import os
from pathlib import Path
import subprocess
import numpy as np
from scipy.ndimage import label, map_coordinates
from scipy.optimize import brentq
from scipy.special import expit
from .surface_contact_screen import Settings, h, cap_fit


def coordinates(c):
    c.validate()
    x=(np.arange(round(2*c.radial_extent/c.dx))+.5)*c.dx-c.radial_extent
    z=(np.arange(round(2*c.axial_half_extent/c.dx))+.5)*c.dx-c.axial_half_extent
    return x,x.copy(),z


def initialize(c,stretch=1.):
    """Same supplied-cap construction; analytic x/y stretch with determinant one.

    Each preparation is discretely volume-matched. This is one elliptic mode,
    not a random perturbation or proof of stability against all 3D modes.
    """
    if not np.isfinite(stretch) or stretch<1: raise ValueError('Finite stretch >=1 required')
    x,y,z=coordinates(c)
    radial=(x[:,None,None]/stretch)**2+(y[None,:,None]*stretch)**2
    split=expit(np.sqrt(2)*z/c.epsilon)[None,None,:]
    def fields(radius):
        distance=np.sqrt(radial+(np.abs(z)[None,None,:]-.75*radius)**2)
        tissue=expit(np.sqrt(2)*(radius-distance)/c.epsilon)
        return np.stack((tissue*split,tissue*(1-split),1-tissue))
    radius=brentq(lambda r: h(fields(r)[0]).sum()*c.dx**3-c.target,.05,.3,xtol=1e-13)
    return np.ascontiguousarray(fields(radius))


def volumes(p,c): return h(p[:2]).sum(axis=(1,2,3))*c.dx**3


def gradient(p,c):
    """Independent Cartesian finite-volume gradient with no-flux boundaries."""
    lap=np.zeros_like(p)
    for axis in (1,2,3):
        lower=[slice(None)]*4;upper=lower.copy()
        lower[axis]=slice(None,-1);upper[axis]=slice(1,None)
        flux=p[tuple(upper)]-p[tuple(lower)]
        lap[tuple(lower)]+=flux;lap[tuple(upper)]-=flux
    g=c.coefficients[:,None,None,None]*(2*p*(1-p)*(1-2*p)-c.epsilon**2*lap/c.dx**2)
    pressure=c.volume_stiffness*(volumes(p,c)-c.target)/c.target
    g[:2]+=pressure[:,None,None,None]*6*p[:2]*(1-p[:2])
    return g


def project(p):
    ordered=np.sort(p,axis=0)[::-1]
    offset=(np.cumsum(ordered,axis=0)-1)/np.arange(1,4)[:,None,None,None]
    rho=np.sum(ordered>offset,axis=0)-1
    tau=np.take_along_axis(offset,rho[None],axis=0)[0]
    return np.maximum(p-tau,0.)


def step(p,c,dt):
    if not np.isfinite(dt) or dt<=0: raise ValueError('Positive finite timestep required')
    return project(p-dt*c.mobility*gradient(p,c))


def energy(p,c):
    k=c.coefficients[:,None,None,None]
    potential=np.sum(k*p*p*(1-p)**2)*c.dx**3
    surface=sum(float(np.sum(k*np.diff(p,axis=axis)**2)) for axis in (1,2,3))
    penalty=c.volume_stiffness*np.sum((volumes(p,c)-c.target)**2)/(2*c.target)
    return float(potential+.5*c.epsilon**2*surface*c.dx+penalty)


def meridians(p,c):
    """Eight radial sections; fixed symmetry plane z=0, no fitted rotations.

    Both registered preparations preserve cell-exchange symmetry across z=0.
    Full 3D fields evolve freely; the observation does not enforce that symmetry.
    """
    r=(np.arange(round(c.radial_extent/c.dx))+.5)*c.dx
    z=(np.arange(p.shape[3])+.5)*c.dx-c.axial_half_extent
    angles=[];fits=[]
    for theta in np.arange(8)*np.pi/4:
        index=np.array(np.broadcast_arrays(
            ((r*np.cos(theta)+c.radial_extent)/c.dx-.5)[:,None],
            ((r*np.sin(theta)+c.radial_extent)/c.dx-.5)[:,None],
            ((z+c.axial_half_extent)/c.dx-.5)[None,:]))
        section=np.stack([map_coordinates(p[i],index,order=1,mode='nearest') for i in range(3)])
        fit=cap_fit(section,c);fits.append(fit)
        if fit['resolved']: angles.append(fit['angle_degrees'])
    resolved=len(angles)==8
    return dict(resolved=resolved,angle_degrees=float(np.mean(angles)) if resolved else None,
        angle_spread=float(np.ptp(angles)) if resolved else None,sections=fits)


def observe(p,c,t):
    if p.dtype!=np.float64 or not np.isfinite(p).all(): raise ValueError('Finite float64 fields required')
    x,y,z=coordinates(c);occ=h(p[:2]);v=occ.sum(axis=(1,2,3))*c.dx**3
    centers=[];ellipticity=[]
    for i in range(2):
        sums=occ[i].sum()
        mx=occ[i].sum(axis=(1,2));my=occ[i].sum(axis=(0,2));mz=occ[i].sum(axis=(0,1))
        center=np.array([mx@x,my@y,mz@z])/sums;centers.append(center.tolist())
        xx=mx@((x-center[0])**2)/sums;yy=my@((y-center[1])**2)/sums
        xy=np.sum(occ[i].sum(axis=2)*(x-center[0])[:,None]*(y-center[1])[None,:])/sums
        ellipticity.append(float(np.sqrt((xx-yy)**2+4*xy*xy)/(xx+yy)))
    core=p[:2]>=.9
    rate=float(np.max(abs(step(p,c,1e-4)-p))/1e-4)
    boundary=max(float(np.max(h(np.take(p[:2],edge,axis=axis)))) for axis in (1,2,3) for edge in (0,-1))
    return dict(time=float(t),energy=energy(p,c),volumes=v.tolist(),centers=centers,
        volume_error=float(np.max(abs(v/c.target-1))),
        separation_over_radius=float(np.linalg.norm(np.array(centers[0])-centers[1])/c.radius),
        ellipticity=ellipticity,phase_peaks=p[:2].max(axis=(1,2,3)).tolist(),
        core_components=[int(label(q)[1]) for q in core],
        core_fraction=(core.sum(axis=(1,2,3))*c.dx**3/c.target).tolist(),
        core_overlap=float(np.sum(np.all(core,axis=0))*c.dx**3),
        boundary_occupancy=boundary,simplex_error=float(np.max(abs(p.sum(axis=0)-1))),
        minimum_phase=float(p.min()),projected_rate=rate,cap=meridians(p,c))


def revolve(section,c):
    """Interpolate the registered axisymmetric field onto Cartesian voxel centres."""
    x,y,z=coordinates(c)
    radius=np.sqrt(x[:,None]**2+y[None,:]**2)
    indices=np.array(np.broadcast_arrays((radius/c.dx-.5)[:,:,None],
        ((z+c.axial_half_extent)/c.dx-.5)[None,None,:]))
    return np.stack([map_coordinates(section[i],indices,order=1,mode='constant',
        cval=0. if i<2 else 1.) for i in range(3)])


_LIBRARY=None
def library():
    global _LIBRARY
    if _LIBRARY is None:
        source=Path(__file__).with_suffix('.cu')
        flags=['-O3','-std=c++17','-arch=sm_61','--fmad=false','--ftz=false',
            '--prec-div=true','--prec-sqrt=true','-ccbin','/usr/bin/g++-12','-shared','-Xcompiler','-fPIC']
        version=subprocess.check_output(['nvcc','--version'])
        key=hashlib.sha256(source.read_bytes()+repr(flags).encode()+version).hexdigest()[:20]
        cache=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/kernel-cache/surface-contact-3d')
        cache.mkdir(parents=True,exist_ok=True)
        binary=cache/f'{key}.so'
        if not binary.exists():
            tmp=binary.with_suffix(f'.{os.getpid()}.tmp.so')
            subprocess.run(['nvcc',*flags,str(source),'-o',str(tmp)],check=True)
            tmp.replace(binary)
        lib=ctypes.CDLL(str(binary));ptr=ctypes.c_void_p;integer=ctypes.c_int;real=ctypes.c_double
        lib.sc_volumes.argtypes=[ptr,ptr,integer,ptr,integer];lib.sc_volumes.restype=integer
        lib.sc_step.argtypes=[ptr]*3+[integer]*3+[real]*7+[ptr,integer];lib.sc_step.restype=integer
        lib.sc_error.argtypes=[integer];lib.sc_error.restype=ctypes.c_char_p
        _LIBRARY=lib
    return _LIBRARY


class GpuDoublet:
    """One-device, float64 PyTorch storage plus tested custom mechanics kernels."""
    def __init__(self,p,c):
        import torch
        self.torch=torch;self.c=c;c.validate()
        if not torch.cuda.is_available(): raise RuntimeError('CUDA required; no silent CPU fallback')
        expected=tuple(map(len,coordinates(c)))
        if p.dtype!=np.float64 or p.shape!=(3,*expected) or not np.isfinite(p).all():
            raise ValueError('Finite matching float64 Cartesian fields required')
        if p.min() < -1e-14 or np.max(abs(p.sum(axis=0)-1))>1e-12:
            raise ValueError('Initial simplex violated')
        self.device=torch.device('cuda:0');self.lib=library()
        self.p=torch.from_numpy(np.ascontiguousarray(p)).to(self.device)
        self.out=torch.empty_like(self.p);self.size=p[0].size
        self.partial=torch.empty((2,(self.size+255)//256),device=self.device,dtype=torch.float64)
        self.volume=torch.empty(2,device=self.device,dtype=torch.float64)

    def check(self,code):
        if code: raise RuntimeError(self.lib.sc_error(code).decode())

    def advance(self,count,dt):
        if not isinstance(count,int) or count<0 or not np.isfinite(dt) or dt<=0:
            raise ValueError('Nonnegative integer steps and positive finite timestep required')
        c=self.c
        if dt*c.mobility*max(c.coefficients)*c.epsilon**2/c.dx**2>1/6:
            raise ValueError('3D explicit diffusion restriction exceeded')
        with self.torch.cuda.device(self.device):
            stream=self.torch.cuda.current_stream(self.device).cuda_stream
            for _ in range(count):
                self.check(self.lib.sc_volumes(self.p.data_ptr(),self.partial.data_ptr(),self.size,stream,0))
                self.torch.sum(self.partial,dim=1,out=self.volume)
                self.volume.mul_(c.dx**3)
                self.check(self.lib.sc_step(self.p.data_ptr(),self.volume.data_ptr(),self.out.data_ptr(),
                    *self.p.shape[1:],c.dx,c.epsilon,c.free_gain,c.volume_stiffness,c.target,c.mobility,dt,stream,0))
                self.p,self.out=self.out,self.p

    def host(self): return self.p.cpu().numpy().copy()
