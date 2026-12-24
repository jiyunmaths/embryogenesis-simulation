"""Unadopted passive CPU prototype; no production imports or default changes.

Only single cells/doublets with constant material coefficients and no division
are supported. NumPy retains the reference volume reduction and attraction
matrix product. The compiled stencil deliberately retains float32 intermediate
roundings, float64 force/carry arithmetic, and the original face-flux order.
Compilation time must be reported separately from measured steady-state time.
"""
import numpy as np
from numba import njit, prange


@njit(parallel=True, fastmath=False, cache=False)
def _update(phi, carry, vf, attraction, updated, next_carry,
            gamma, width_squared, dx_squared, repulsion, dt):
    count, n, _, _ = phi.shape
    clipped = 0
    r32 = np.float32(repulsion)
    one = np.float32(1.)
    two = np.float32(2.)
    face_gamma = .5 * (gamma + gamma)
    for slab in prange(count * n):
        cell, i = slab // n, slab % n
        for j in range(n):
            for k in range(n):
                p = phi[cell, i, j, k]
                complement = np.float32(one - p)
                twice = np.float32(two * p)
                derivative = np.float32(np.float32(twice * complement) *
                                        np.float32(one - twice))
                square = np.float32(p * p)
                if count == 2:
                    a = phi[0, i, j, k]
                    b = phi[1, i, j, k]
                    total_square = np.float32(np.float32(a*a) + np.float32(b*b))
                    excluded = np.float32(total_square - square)
                else:
                    excluded = np.float32(square - square)
                div = 0.
                if i < n-1:
                    difference = np.float32(phi[cell, i+1, j, k] - p)
                    div += face_gamma * np.float64(difference) / dx_squared
                if i > 0:
                    difference = np.float32(p - phi[cell, i-1, j, k])
                    div -= face_gamma * np.float64(difference) / dx_squared
                if j < n-1:
                    difference = np.float32(phi[cell, i, j+1, k] - p)
                    div += face_gamma * np.float64(difference) / dx_squared
                if j > 0:
                    difference = np.float32(p - phi[cell, i, j-1, k])
                    div -= face_gamma * np.float64(difference) / dx_squared
                if k < n-1:
                    difference = np.float32(phi[cell, i, j, k+1] - p)
                    div += face_gamma * np.float64(difference) / dx_squared
                if k > 0:
                    difference = np.float32(p - phi[cell, i, j, k-1])
                    div -= face_gamma * np.float64(difference) / dx_squared
                force = width_squared * div - gamma * np.float64(derivative)
                force += ((vf[cell] * 6.) * np.float64(p)) * np.float64(complement)
                repulsive = np.float32(np.float32(r32 * p) * excluded)
                force -= np.float64(repulsive)
                force += np.float64(derivative) * attraction[cell, i, j, k]
                effective = np.float64(p) + (carry[cell, i, j, k] + dt * force)
                rounded = np.float32(effective)
                outside = rounded < 0. or rounded > 1.
                if outside:
                    clipped += 1
                    next_carry[cell, i, j, k] = 0.
                    updated[cell, i, j, k] = np.float32(0. if rounded < 0. else 1.)
                else:
                    next_carry[cell, i, j, k] = effective - np.float64(rounded)
                    updated[cell, i, j, k] = rounded
    return clipped


def _signature(sim):
    c = sim.config
    return (c.grid, c.extent, c.dt, c.interface_width, c.surface_tension,
            c.volume_stiffness, c.repulsion, c.adhesion, c.feedback,
            c.polarity_enabled, c.polarity_tension)


def _validate(sim):
    from embryo.development_reference import ReferenceDevelopment
    if not isinstance(sim, ReferenceDevelopment):
        raise TypeError('Prototype requires the actual reference simulation state')
    c = sim.config
    if c.feedback or c.polarity_enabled or c.polarity_tension != 0.:
        raise ValueError('Only feedback-off, polarity-off passive calibration is supported')
    if sim.divisions or np.any(sim.polarity != 0.):
        raise ValueError('Division events and nonzero polarity are unsupported')
    if sim.phi.ndim != 4 or len(sim.phi) not in (1, 2):
        raise ValueError('Only one or two cubic cell fields are supported')
    if sim.phi.shape != (len(sim.phi), c.grid, c.grid, c.grid):
        raise ValueError('Grid and state shape differ')
    if (sim.phi.dtype != np.float32 or sim.phase_carry.dtype != np.float64 or
            sim.phase_carry.shape != sim.phi.shape or
            not sim.phi.flags.c_contiguous or not sim.phase_carry.flags.c_contiguous):
        raise ValueError('Contiguous float32 phase and float64 carry required')
    if np.shares_memory(sim.phi, sim.phase_carry):
        raise ValueError('Phase and carry inputs must not overlap in memory')


class PassiveNumbaStepper:
    """Separate, explicitly selected prototype for an unchanged reference state.

    ``step()`` performs mechanics only, just like ``mechanical_step``; it does
    not change the time, chemistry or random generators. The caller retains
    the original physical-clock wrapper and its numerical/diagnostic checks.
    Buffers alternate without writing to the active input arrays.
    """
    def __init__(self, sim):
        _validate(sim)
        self.sim, self.signature = sim, _signature(sim)
        self.updated = np.empty_like(sim.phi)
        self.carry = np.empty_like(sim.phase_carry)

    def step(self):
        sim, c = self.sim, self.sim.config
        _validate(sim)
        if _signature(sim) != self.signature:
            raise ValueError('Configuration changed after prototype construction')
        if (sim.phi.shape != self.updated.shape or sim.phase_carry.shape != self.carry.shape or
                self.updated.dtype != np.float32 or self.carry.dtype != np.float64 or
                not self.updated.flags.c_contiguous or not self.carry.flags.c_contiguous):
            raise ValueError('Cell count, shape or cached output buffers changed')
        if (np.shares_memory(self.updated, self.carry) or
                any(np.shares_memory(source, destination)
                    for source in (sim.phi, sim.phase_carry)
                    for destination in (self.updated, self.carry))):
            raise ValueError('Active inputs and cached output buffers must not alias')
        # Keep the exact reference reductions and BLAS arithmetic outside JIT.
        volumes = sim.volumes()
        _, adhesion = sim.material_coefficients()
        shell2 = (sim.phi * (1-sim.phi))**2
        attraction = (adhesion @ shell2.reshape(len(sim.phi), -1)).reshape(sim.phi.shape)
        vf = c.volume_stiffness * (sim.target-volumes) / sim.target
        clipped = _update(sim.phi, sim.phase_carry, vf, attraction,
            self.updated, self.carry, float(c.surface_tension),
            float(c.interface_width**2), float(sim.dx**2),
            float(c.repulsion), float(c.dt))
        old_phi, old_carry = sim.phi, sim.phase_carry
        sim.phi, sim.phase_carry = self.updated, self.carry
        self.updated, self.carry = old_phi, old_carry
        sim.volume_projection_max = 0.
        sim.clipped_fraction = clipped / sim.phi.size


def mechanical_step(sim):
    """Mechanics-only function API with buffers cached on this prototype state.

    This is never installed as a reference method or imported by production.
    Explicit callers may benchmark it directly against the reference method.
    """
    stepper = getattr(sim, '_passive_numba_stepper', None)
    if stepper is None:
        stepper = PassiveNumbaStepper(sim)
        sim._passive_numba_stepper = stepper
    if not isinstance(stepper, PassiveNumbaStepper) or stepper.sim is not sim:
        raise ValueError('Prototype buffer owner differs from the supplied state')
    stepper.step()

