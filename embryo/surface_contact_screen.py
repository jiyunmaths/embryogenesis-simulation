"""Experimental axisymmetric, three-phase tension screen; not a production backend.

Cell phases and an explicit medium occupy a simplex. Interface coefficients
encode separate cell-medium and cell-cell costs. All arrays are float64.
Axisymmetric quadrature represents a 3D doublet, but excludes off-axis modes.
"""
from dataclasses import dataclass, asdict
import numpy as np
from numba import njit
from scipy.ndimage import label
from scipy.optimize import brentq
from scipy.special import expit


@dataclass(frozen=True)
class Settings:
    dx: float = .014
    radial_extent: float = .63
    axial_half_extent: float = .84
    epsilon: float = .0425
    radius: float = .2
    free_gain: float = 1.
    volume_stiffness: float = 48.
    mobility: float = 2.

    def validate(self):
        values = np.array(list(asdict(self).values()))
        if not np.isfinite(values).all() or np.any(values <= 0):
            raise ValueError("Positive finite settings required")
        if self.free_gain <= .75:
            raise ValueError("Positive medium coefficient requires free_gain > .75")
        for length in (self.radial_extent, 2*self.axial_half_extent):
            if abs(length/self.dx-round(length/self.dx)) > 1e-9:
                raise ValueError("Domain must contain an integer number of voxels")

    @property
    def coefficients(self):
        # sigma_ij = (k_i+k_j)*epsilon*sqrt(2)/6 on a binary planar interface.
        return np.array([1.5, 1.5, 2*self.free_gain-1.5])

    @property
    def target(self):
        return 4*np.pi*self.radius**3/3

    @property
    def tensions(self):
        unit = self.epsilon*np.sqrt(2)/6
        return dict(cell_medium=2*self.free_gain*unit, cell_cell=3*unit,
                    alpha=.75/self.free_gain)


def mesh(c):
    c.validate()
    r = (np.arange(round(c.radial_extent/c.dx))+.5)*c.dx
    z = (np.arange(round(2*c.axial_half_extent/c.dx))+.5)*c.dx-c.axial_half_extent
    weights = np.broadcast_to(2*np.pi*r[:, None]*c.dx**2, (len(r), len(z))).copy()
    return r, z, weights


def h(p):
    return p*p*(3-2*p)


def initialize(c, preparation):
    """Volume-matched supplied doublets; no random draws or imported trajectories."""
    if preparation not in ('tangent', 'cap'):
        raise ValueError("Unknown preparation")
    r, z, w = mesh(c)
    alpha = 1. if preparation == 'tangent' else .75
    split = expit(np.sqrt(2)*z/c.epsilon)
    def fields(radius):
        distance = np.sqrt(r[:, None]**2+(np.abs(z)[None, :]-alpha*radius)**2)
        tissue = expit(np.sqrt(2)*(radius-distance)/c.epsilon)
        return np.stack((tissue*split, tissue*(1-split), 1-tissue))
    radius = brentq(lambda value: np.sum(h(fields(value)[0])*w)-c.target,
                    .05, .3, xtol=1e-13)
    return fields(radius)


@njit(cache=True)
def _project3(a, b, c):
    """Euclidean projection onto nonnegative unit-sum fractions."""
    hi, mid, lo = a, b, c
    if hi < mid: hi, mid = mid, hi
    if mid < lo: mid, lo = lo, mid
    if hi < mid: hi, mid = mid, hi
    tau = (hi+mid+lo-1)/3
    if lo <= tau:
        tau = (hi+mid-1)/2
        if mid <= tau: tau = hi-1
    return max(a-tau, 0.), max(b-tau, 0.), max(c-tau, 0.)


@njit(cache=True)
def gradient(p, dx, epsilon, coefficients, stiffness, target):
    """Variational derivative per physical volume of the discrete energy."""
    _, nr, nz = p.shape
    volumes = np.zeros(2)
    for i in range(2):
        for j in range(nr):
            weight = 2*np.pi*(j+.5)*dx**3
            for k in range(nz):
                x = p[i,j,k]
                volumes[i] += x*x*(3-2*x)*weight
    out = np.empty_like(p)
    for i in range(3):
        pressure = stiffness*(volumes[i]-target)/target if i < 2 else 0.
        for j in range(nr):
            for k in range(nz):
                x = p[i,j,k]
                radial = 0.
                if j+1 < nr: radial += (j+1)*(p[i,j+1,k]-x)
                if j > 0: radial -= j*(x-p[i,j-1,k])
                lap = radial/(j+.5)
                if k+1 < nz: lap += p[i,j,k+1]-x
                if k > 0: lap += p[i,j,k-1]-x
                out[i,j,k] = coefficients[i]*(2*x*(1-x)*(1-2*x)-epsilon**2*lap/dx**2)
                out[i,j,k] += pressure*6*x*(1-x)
    return out


@njit(cache=True)
def step(p, dt, dx, epsilon, coefficients, stiffness, target, mobility):
    g = gradient(p, dx, epsilon, coefficients, stiffness, target)
    out = np.empty_like(p)
    for j in range(p.shape[1]):
        for k in range(p.shape[2]):
            out[:,j,k] = _project3(p[0,j,k]-dt*mobility*g[0,j,k],
                                  p[1,j,k]-dt*mobility*g[1,j,k],
                                  p[2,j,k]-dt*mobility*g[2,j,k])
    return out


@njit(cache=True)
def advance(p, steps, dt, dx, epsilon, coefficients, stiffness, target, mobility):
    for _ in range(steps):
        p = step(p, dt, dx, epsilon, coefficients, stiffness, target, mobility)
    return p


def arguments(c):
    return (c.dx, c.epsilon, c.coefficients, c.volume_stiffness, c.target, c.mobility)


def energy(p, c):
    r, z, w = mesh(c)
    bulk = np.sum(c.coefficients[:,None,None]*p*p*(1-p)**2*w)
    radial_w = 2*np.pi*np.arange(1,len(r))*c.dx**3
    radial = np.sum(c.coefficients[:,None,None]*np.diff(p,axis=1)**2*radial_w[None,:,None])
    axial = np.sum(c.coefficients[:,None,None]*np.diff(p,axis=2)**2*w[None,:,:-1])
    volumes = np.sum(h(p[:2])*w,axis=(1,2))
    penalty = c.volume_stiffness*np.sum((volumes-c.target)**2)/(2*c.target)
    return float(bulk+.5*c.epsilon**2*(radial+axial)/c.dx**2+penalty)


def cap_fit(p, c):
    """Fit the upper free phi=.5 contour away from the diffuse junction.

    Return a cap-based geometric proxy, independently of input tensions.
    Reject a negative centre, poor fit, or unresolved contact rim.
    """
    r, z, _ = mesh(c)
    mid = .5*(p[2,:,len(z)//2-1]+p[2,:,len(z)//2])
    cross = np.flatnonzero((mid[:-1] < .5)&(mid[1:] >= .5))
    base = dict(resolved=False, angle_degrees=None, radius=None, center=None,
                fit_rms_over_radius=None, contact_radius=None)
    if len(cross) != 1: return dict(base, reason='No unique medium rim')
    k = cross[0]
    rim = float(np.interp(.5,mid[k:k+2],r[k:k+2]))
    base['contact_radius'] = rim
    if rim < 2*c.dx: return dict(base,reason='Rim below two voxels')
    zs, rs = [], []
    for k in np.flatnonzero(z >= 2*c.epsilon):
        line = p[0,:,k]
        crossings = np.flatnonzero((line[:-1] >= .5)&(line[1:] < .5))
        if len(crossings) == 1:
            j = crossings[0]
            radius = np.interp(.5,line[j:j+2][::-1],r[j:j+2][::-1])
            if radius >= 2*c.dx:
                zs.append(z[k]); rs.append(radius)
    if len(zs) < 5: return dict(base,reason='Too few cap samples')
    zs, rs = np.array(zs), np.array(rs)
    slope, intercept = np.linalg.lstsq(np.c_[zs,np.ones(len(zs))],rs**2+zs**2,rcond=None)[0]
    center = slope/2
    radius2 = intercept+center**2
    if radius2 <= 0: return dict(base,reason='Invalid fitted radius')
    radius = np.sqrt(radius2)
    rms = float(np.sqrt(np.mean((np.sqrt(rs**2+(zs-center)**2)-radius)**2))/radius)
    base.update(radius=float(radius),center=float(center),fit_rms_over_radius=rms)
    if not 0 <= center/radius <= 1 or rms > .02:
        return dict(base,reason='Non-cap geometry or poor fit')
    return dict(base,resolved=True,angle_degrees=float(2*np.degrees(np.arccos(center/radius))),reason=None)


def observe(p, c, t):
    if not np.isfinite(p).all(): raise FloatingPointError('Nonfinite phase')
    r, z, w = mesh(c)
    volume = np.sum(h(p[:2])*w,axis=(1,2))
    centers = np.sum(h(p[:2])*w*z,axis=(1,2))/volume
    core = p[:2] >= .9
    rate = (step(p,1e-4,*arguments(c))-p)/1e-4
    boundary = max(float(np.max(h(p[:2,-1,:]))),float(np.max(h(p[:2,:,0]))),float(np.max(h(p[:2,:,-1]))))
    return dict(time=float(t), energy=energy(p,c), volumes=volume.tolist(),
        volume_error=float(np.max(abs(volume/c.target-1))),
        separation_over_radius=float(abs(centers[0]-centers[1])/c.radius),
        phase_peaks=np.max(p[:2],axis=(1,2)).tolist(),
        core_components=[int(label(x)[1]) for x in core],
        core_fraction=(np.sum(core*w,axis=(1,2))/c.target).tolist(),
        core_overlap=float(np.sum(np.all(core,axis=0)*w)),
        simplex_error=float(np.max(abs(p.sum(axis=0)-1))),
        minimum_phase=float(p.min()), boundary_occupancy=boundary,
        projected_rate=float(np.max(abs(rate))), cap=cap_fit(p,c))


def planar_check(c, dx, pair):
    """Binary tanh profile energy quadrature; includes absent-phase relaxation."""
    n = round(.84/dx)
    x = (np.arange(n)+.5)*dx-.42
    p = np.zeros((3,1,n))
    p[pair[0],0] = expit(-np.sqrt(2)*x/c.epsilon)
    p[pair[1],0] = 1-p[pair[0],0]
    def cost(q):
        return float(np.sum(c.coefficients[:,None,None]*q*q*(1-q)**2)*dx +
            .5*c.epsilon**2*np.sum(c.coefficients[:,None,None]*np.diff(q,axis=2)**2)/dx)
    before = cost(p)
    # Fixed finite horizon; no volume constraint in this planar material check.
    dt = .0009375
    endpoint = advance(p,1600,dt,dx,c.epsilon,c.coefficients,0.,1.,c.mobility)
    expected = float(sum(c.coefficients[list(pair)])*c.epsilon*np.sqrt(2)/6)
    other = next(i for i in range(3) if i not in pair)
    return dict(pair=list(pair),dx=dx,expected=expected,initial=before,relaxed=cost(endpoint),
                relative_error=abs(cost(endpoint)/expected-1),
                third_phase_peak=float(endpoint[other].max()))
