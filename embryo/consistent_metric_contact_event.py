"""Prescribed mesh separation and finite-film exchange; not mechanics integration."""
from fractions import Fraction
import numpy as np
from scipy.linalg import expm

OPEN, CLOSE = Fraction(43, 100), Fraction(57, 100)
EDGES = ((0, 1), (0, 3), (1, 3), (3, 2))

def triangle_area(x, faces):
    p = x[faces]
    return float(np.linalg.norm(np.cross(p[:, 1]-p[:, 0], p[:, 2]-p[:, 0]), axis=1).sum()/2)

def signed_volume(x, faces):
    p = x[faces]
    return float(np.einsum('ij,ij->i', p[:, 0], np.cross(p[:, 1], p[:, 2])).sum()/6)

def open_mesh(x, faces, gap):
    ids = [np.unique(f) for f in faces]
    if not np.all(x[ids[0], 2] >= 0) or not np.all(x[ids[1], 2] <= 0):
        raise ValueError('source shells do not lie in opposing half-spaces')
    local = [x[ids[k]].copy() for k in range(2)]
    local[0][:, 2] += gap/2
    local[1][:, 2] -= gap/2
    mapped = [np.searchsorted(ids[k], faces[k]) for k in range(2)]
    return ids, local, mapped

def opening(m, volume, film_volume):
    m = np.array(m, dtype=float, copy=True); v = np.array(volume, dtype=float, copy=True)
    if not 0 < film_volume < v[2] or m[3] != 0 or v[3] != 0:
        raise ValueError('invalid donor/film state')
    transferred = m[2] * film_volume / v[2]
    m[2] -= transferred; m[3] = transferred
    v[2] -= film_volume; v[3] = film_volume
    return m, v

def closing(m, volume):
    m = np.array(m, dtype=float, copy=True); v = np.array(volume, dtype=float, copy=True)
    if v[3] <= 0: raise ValueError('film is absent')
    m[2] += m[3]; m[3] = 0
    v[2] += v[3]; v[3] = 0
    return m, v

def edge_rates(volume, area, phase, impermeable):
    v = np.asarray(volume)
    k = np.array([.2*area, 0., 0., 0.]) if phase == 'bonded' else np.array([0., .15*area, .15*area, .1*area])
    if impermeable and phase == 'gap': k[:] = 0
    r = np.zeros((4, 4))
    for e, (i, j) in enumerate(EDGES):
        if k[e] > 0:
            if v[i] <= 0 or v[j] <= 0: raise ValueError('conductance to inactive compartment')
            r[e, i] = k[e]/v[i]; r[e, j] = -k[e]/v[j]
    return r

def advance(m, flux, volume, area, phase, impermeable, dt):
    rate = edge_rates(volume, area, phase, impermeable)
    incidence = np.zeros((4, 4))
    for e, (i,j) in enumerate(EDGES): incidence[i,e]=-1; incidence[j,e]=1
    block = np.zeros((8, 8)); block[:4,:4] = incidence @ rate; block[4:,:4] = rate
    value = expm(dt*block) @ np.r_[m, flux]
    return value[:4], value[4:]

def simulate(volumes, area, branch, denominator):
    if branch not in ('event', 'impermeable', 'fixed', 'uniform'): raise ValueError('unknown branch')
    v = np.r_[volumes, 2., 0.].astype(float)
    c = np.array([.4,.4,.4]) if branch == 'uniform' else np.array([1.,.2,.3])
    m = np.r_[c * v[:3], 0.]; flux = np.zeros(4); maps = np.zeros(4)
    times = [0.]; amounts = [m.copy()]; caps = [v.copy()]; fluxes = [flux.copy()]; map_changes = [maps.copy()]; phases = [0]; events=[]
    clock=Fraction(0); end=Fraction(1); evented = branch != 'fixed'
    # Exact rational clocks: split a nominal fixed interval at an event without skipping it.
    boundaries=sorted(set([Fraction(i,denominator) for i in range(denominator+1)] + ([OPEN,CLOSE] if evented else [])))
    for stop in boundaries[1:]:
        phase = 'gap' if evented and OPEN <= clock < CLOSE else 'bonded'
        m, flux=advance(m, flux, v, area, phase, branch == 'impermeable', float(stop-clock))
        clock=stop
        times.append(float(clock));amounts.append(m.copy());caps.append(v.copy());fluxes.append(flux.copy());map_changes.append(maps.copy());phases.append(1 if phase=='gap' else 0)
        if evented and clock in (OPEN,CLOSE):
            oldm=m.copy(); oldv=v.copy()
            m,v=opening(m,v,.1*area) if clock==OPEN else closing(m,v)
            delta=m-oldm; maps+=delta
            events.append(dict(time=float(clock), kind='open' if clock==OPEN else 'close', before=oldm.tolist(),after=m.tolist(), volume_before=oldv.tolist(),volume_after=v.tolist(), delta=delta.tolist()))
            times.append(float(clock));amounts.append(m.copy());caps.append(v.copy());fluxes.append(flux.copy());map_changes.append(maps.copy());phases.append(2 if clock==OPEN else 3)
    return dict(times=np.array(times),amounts=np.array(amounts),volumes=np.array(caps),fluxes=np.array(fluxes),map_changes=np.array(map_changes),phases=np.array(phases),events=events)
