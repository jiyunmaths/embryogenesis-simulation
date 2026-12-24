"""First-order bidirectional coupling on confined convex power cells.

This is an engineering model with moving mechanical seeds and reconstructed
flat faces. It does not provide free multicell surface vertices, division,
experimental calibration or a biological identity definition. Chemical signal
pools retain full amount dynamics and the published intracellular circuit.
Changing material coefficients perform effective material work; total surface
energy need not decrease during chemistry or polarity relaxation.
"""
from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np
from scipy.integrate import BDF, Radau

from .power_partition import PowerPartitionMechanics, require_resolved_contacts


OBSERVATION_ENDPOINT_NEIGHBORS = 4


def canonical_observation_endpoint(native_endpoint, observation_endpoint):
    """Return a declared endpoint only within four representable neighbors.

    This policy removes arithmetic-sized observation tails; it is not a
    physical-step tolerance. In particular, the spacing below a power of two
    can differ from that above it. The caller must first establish that the
    unchanged mechanical step advances both native clocks and accepted its
    full requested interval. Chemistry must integrate to the returned clock.
    """
    native, target = float(native_endpoint), float(observation_endpoint)
    if not math.isfinite(native) or not math.isfinite(target):
        raise ValueError('Observation endpoints must be finite')
    lower = upper = target
    for _ in range(OBSERVATION_ENDPOINT_NEIGHBORS):
        lower = math.nextafter(lower, -math.inf)
        upper = math.nextafter(upper, math.inf)
    if lower <= native <= upper:
        return target, target-native
    return native, 0.


@dataclass(frozen=True)
class MaterialLaw:
    cg: float = .25
    ca: float = .35
    chi: float = .35
    Nref: float = .928
    tau_p: float = 10.
    gamma_medium: float = 1.
    gamma_contact: float = .6
    wall_tension: float = .2

    def __post_init__(self):
        if not all(np.isfinite(value) for value in self.__dict__.values()):
            raise ValueError('Material coefficients must be finite')
        if abs(self.cg)+abs(self.ca) >= 1 or abs(self.chi) >= 1:
            raise ValueError('Positive tension bounds require |cg|+|ca|<1 and |chi|<1')
        if min(self.Nref, self.tau_p, self.gamma_medium, self.gamma_contact) <= 0 or self.wall_tension < 0:
            raise ValueError('Positive scales and nonnegative wall tension required')


@dataclass(frozen=True)
class CouplingState:
    sites: np.ndarray
    weights: np.ndarray
    chemicals: np.ndarray
    budgets: np.ndarray
    polarity: np.ndarray
    tau: float = 0.
    mechanical_time: float = 0.


class ContactCouplingError(FloatingPointError):
    """A failed step with diagnostic partial evidence, never a resume checkpoint."""
    def __init__(self, message, partial):
        super().__init__(message)
        self.partial = partial


class _MaterialMechanics(PowerPartitionMechanics):
    def evaluate(self, sites, weights=None):
        geometry, constraint = self.partition.constrain_volumes(
            sites, self.target_volumes, weights, relative_tolerance=self.volume_tolerance)
        require_resolved_contacts(geometry)
        return self.material_energy(geometry), geometry, constraint


class ContactCoupler:
    """Lie step: frozen-material mechanics, full chemistry, exact polarity map.

    The actual accepted mechanical interval h sets chemical duration h/rho.
    Chemistry sees linearly interpolated endpoint areas, or explicitly fixed
    initial contacts. Material work is evaluated at the same new geometry.
    A coupler instance owns one initial budget reference and is not thread-safe.
    """
    energy_accounting_fraction = .01
    maximum_budget_halvings = 12
    maximum_physical_backtracks = 16

    def __init__(self, base_mechanics, spatial_circuit, law=MaterialLaw(), *,
                 clock_factor=.002, permeability=.2, fixed_chemical_contacts=False,
                 polarity_enabled=True, chemical_method='Radau', chemical_rtol=1e-12,
                 chemical_atol=1e-14, chemical_max_step=.25, energy_fraction=.01,
                 chemical_sample_times=None):
        self.chemistry, self.law = spatial_circuit, law
        self.n_cells = spatial_circuit.n_cells
        self.n_pools = base_mechanics.partition.n_cells
        if spatial_circuit.n_pools != self.n_pools or spatial_circuit.n_medium != 1:
            raise ValueError('One explicit medium pool after the biological cells is required')
        if chemical_method not in ('Radau', 'BDF'):
            raise ValueError('Use Radau or BDF for full ligand dynamics')
        if not np.isfinite(energy_fraction) or not 0 < energy_fraction <= .01:
            raise ValueError('energy_fraction must be positive and at most .01')
        for name, value in dict(clock_factor=clock_factor, permeability=permeability,
                                chemical_rtol=chemical_rtol, chemical_atol=chemical_atol,
                                chemical_max_step=chemical_max_step).items():
            if not np.isfinite(value) or value <= 0:
                raise ValueError(name+' must be positive and finite')
        self.clock_factor, self.permeability = float(clock_factor), float(permeability)
        self.fixed_chemical_contacts = bool(fixed_chemical_contacts)
        self.polarity_enabled = bool(polarity_enabled)
        self.chemical_method, self.chemical_rtol = chemical_method, chemical_rtol
        self.chemical_atol, self.chemical_max_step = chemical_atol, chemical_max_step
        self.energy_fraction = self.energy_accounting_fraction = float(energy_fraction)
        samples = np.array([]) if chemical_sample_times is None else np.asarray(chemical_sample_times, dtype=float)
        if samples.ndim != 1 or not np.all(np.isfinite(samples)) or np.any(samples < 0) or np.any(np.diff(samples) <= 0):
            raise ValueError('Chemical observation clocks must be nonnegative and strictly increasing')
        self.chemical_sample_times = samples.copy()
        self.mechanics = _MaterialMechanics(base_mechanics.partition, base_mechanics.initial_sites,
            base_mechanics.surface_tensions, base_mechanics.wall_tensions, base_mechanics.anchors,
            base_mechanics.tether_stiffness, force_epsilon=base_mechanics.force_epsilon,
            mobility=base_mechanics.mobility, volume_tolerance=base_mechanics.volume_tolerance,
            armijo=base_mechanics.armijo)
        self.mechanics.target_volumes = base_mechanics.target_volumes.copy()
        baseline = np.full((self.n_pools, self.n_pools), law.gamma_contact)
        baseline[-1, :], baseline[:, -1] = law.gamma_medium, law.gamma_medium
        baseline[np.diag_indices(self.n_pools)] = 0.
        if not np.array_equal(baseline, base_mechanics.surface_tensions) or not np.all(base_mechanics.wall_tensions == law.wall_tension):
            raise ValueError('Base mechanics must match the declared baseline tensions')
        self._frozen_chemicals = self._frozen_polarity = None
        self.mechanics.material_energy = lambda geometry: self.energy(
            geometry, self._frozen_chemicals, self._frozen_polarity)
        self._initial_chemicals = self._initial_budgets = self._initial_areas = None

    def material_coefficients(self, chemicals):
        y = self.chemistry._state(chemicals)
        N = np.asarray(y[:4*self.n_cells].reshape(self.n_cells, 4)[:, 1], dtype=float)
        r = (N*N-self.law.Nref**2)/(N*N+self.law.Nref**2)
        factors = 1+self.law.cg*(r[:, None]+r[None, :])/2-self.law.ca*r[:, None]*r[None, :]
        tensions = np.zeros((self.n_pools, self.n_pools))
        tensions[:self.n_cells, :self.n_cells] = self.law.gamma_contact*factors
        tensions[:self.n_cells, -1] = self.law.gamma_medium*(1+self.law.cg*r)
        tensions[-1, :self.n_cells] = tensions[:self.n_cells, -1]
        tensions[np.diag_indices(self.n_pools)] = 0.
        return dict(activity=r, isotropic_tensions=tensions)

    def polarity_target(self, geometry):
        require_resolved_contacts(geometry)
        target = np.zeros((self.n_cells, 3))
        for owner in range(self.n_cells):
            denominator = 0.
            for face in geometry['cells'][owner]['polygons']:
                if face['neighbor'] >= 0:
                    denominator += face['area']
                    if face['neighbor'] == self.n_pools-1:
                        target[owner] += face['area']*face['normal']
            if denominator > 0:
                target[owner] /= denominator
        if np.any(np.linalg.norm(target, axis=1) > 1+1e-12):
            raise FloatingPointError('Geometry-driven polarity target escaped unit ball')
        return target

    def energy_terms(self, geometry, chemicals, polarity):
        require_resolved_contacts(geometry)
        p = self._polarity(polarity)
        tensions = self.material_coefficients(chemicals)['isotropic_tensions']
        isotropic = .5*float(np.sum(tensions*geometry['areas']))
        directional = 0.
        if self.polarity_enabled:
            for owner in range(self.n_cells):
                for face in geometry['cells'][owner]['polygons']:
                    if face['neighbor'] == self.n_pools-1:
                        directional -= tensions[owner, -1]*self.law.chi*face['area']*float(p[owner]@face['normal'])
        wall = float(self.mechanics.wall_tensions@geometry['wall_areas'])
        loading = .5*float(np.sum(self.mechanics.tether_stiffness[:, None]*(geometry['sites']-self.mechanics.anchors)**2))
        return dict(isotropic=isotropic, polarity=directional, wall=wall, loading=loading,
                    total=isotropic+directional+wall+loading)

    def energy(self, geometry, chemicals, polarity):
        return self.energy_terms(geometry, chemicals, polarity)['total']

    def _polarity(self, value):
        result = np.asarray(value, dtype=float)
        if result.shape != (self.n_cells, 3) or not np.all(np.isfinite(result)) or np.any(np.linalg.norm(result, axis=1) > 1+1e-12):
            raise ValueError('Finite polarity vectors in the unit ball are required')
        return result

    def initial_state(self, chemicals, budgets=None, polarity=None):
        if np.iscomplexobj(chemicals):
            raise ValueError('Physical initial chemicals must be real')
        chemicals = np.asarray(self.chemistry._state(chemicals), dtype=float).copy()
        if max(np.max(-chemicals/self.chemistry.upper_bounds),
               np.max(chemicals/self.chemistry.upper_bounds-1)) > 1e-12:
            raise ValueError('Initial chemical state is outside the physical box')
        budgets = np.zeros(2) if budgets is None else np.asarray(budgets, dtype=float).copy()
        polarity = np.zeros((self.n_cells, 3)) if polarity is None else self._polarity(polarity).copy()
        if budgets.shape != (2,) or not np.all(np.isfinite(budgets)):
            raise ValueError('Two finite cumulative amount budgets are required')
        if not self.polarity_enabled and np.any(polarity != 0):
            raise ValueError('Disabled polarity requires zero initial vectors')
        self._frozen_chemicals, self._frozen_polarity = chemicals, polarity
        _, geometry, _ = self.mechanics.evaluate(self.mechanics.initial_sites)
        self._initial_chemicals, self._initial_budgets = chemicals.copy(), budgets.copy()
        self._initial_areas = geometry['areas'].copy()
        return CouplingState(geometry['sites'].copy(), geometry['weights'].copy(), chemicals,
                             budgets, polarity)

    def mechanical_gradient(self, state, epsilon=None):
        self._frozen_chemicals, self._frozen_polarity = state.chemicals.copy(), state.polarity.copy()
        return self.mechanics.gradient(state.sites, state.weights, epsilon=epsilon)

    def observe(self, state):
        geometry = self.mechanics.partition.geometry(state.sites, state.weights)
        require_resolved_contacts(geometry)
        contacts = self._initial_areas if self.fixed_chemical_contacts else geometry['areas']
        return dict(geometry=geometry, material=self.material_coefficients(state.chemicals),
            energy_terms=self.energy_terms(geometry, state.chemicals, state.polarity),
            polarity_target=self.polarity_target(geometry),
            chemical_bounds=self.chemistry.physical_bounds.copy(),
            chemical_upper_bounds=self.chemistry.upper_bounds.copy(),
            chemical_conductances=self.permeability*contacts,
            budget_residual=self.chemistry.budget_residual(state.chemicals,
                state.budgets-self._initial_budgets, self._initial_chemicals))

    def _mechanical_step(self, state, requested_dt):
        """Source Armijo law plus a bounded, separately recorded budget guard."""
        attempts = []
        try:
            energy, before, _ = self.mechanics.evaluate(state.sites, state.weights)
            gradient = self.mechanics.gradient(state.sites, before['weights'])
        except (FloatingPointError, np.linalg.LinAlgError) as exc:
            raise ContactCouplingError(str(exc), dict(stage='mechanical_force', attempts=attempts,
                diagnostics=getattr(exc, 'diagnostics', None))) from exc
        velocity = -self.mechanics.mobility*gradient
        dissipation = self.mechanics.mobility*float(np.sum(gradient*gradient))
        cap = requested_dt
        for budget_halvings in range(self.maximum_budget_halvings+1):
            physical_accepted = False
            for backtrack in range(self.maximum_physical_backtracks+1):
                h = cap*2.**(-backtrack)
                candidate = before['sites']+h*velocity
                attempt = dict(requested_dt=requested_dt, inner_cap=cap, dt=h,
                    budget_halvings=budget_halvings, physical_backtracks=backtrack,
                    accepted=False, physical_step_accepted=False, energy_accounting_checked=False,
                    energy_after=None, reason='pending')
                try:
                    after, geometry, constraint = self.mechanics.evaluate(candidate, before['weights'])
                    physical_accepted = bool(after <= energy-self.mechanics.armijo*h*dissipation)
                    attempt.update(energy_after=after, physical_step_accepted=physical_accepted,
                                   reason='accepted' if physical_accepted else 'armijo_energy')
                except (FloatingPointError, np.linalg.LinAlgError) as exc:
                    attempt.update(reason=str(exc), diagnostics=getattr(exc, 'diagnostics', None))
                attempts.append(attempt)
                if physical_accepted:
                    break
            if not physical_accepted:
                raise ContactCouplingError('Mechanical Armijo/geometry search exhausted',
                    dict(stage='mechanical_step', attempts=attempts))
            loss, prediction = energy-after, h*dissipation
            defect = abs(loss-prediction)
            roundoff = 128*np.finfo(float).eps*max(1., abs(energy))
            tolerance = self.energy_accounting_fraction*max(abs(loss), abs(prediction))+roundoff
            accepted = defect <= tolerance
            attempts[-1].update(accepted=accepted, energy_accounting_checked=True,
                energy_accounting_loss=loss, energy_accounting_prediction=prediction,
                energy_accounting_defect=defect, energy_accounting_tolerance=tolerance,
                energy_accounting_roundoff=roundoff, reason='accepted' if accepted else 'energy_accounting')
            if accepted:
                return before, geometry, dict(requested_dt=requested_dt, accepted_dt=h,
                    budget_halvings=budget_halvings, attempts=attempts, gradient=gradient,
                    velocity=velocity, dissipation_rate=dissipation, energy_before=energy,
                    energy_after=after, energy_fraction=self.energy_fraction,
                    maximum_volume_relative_error=constraint['maximum_volume_relative_error'])
            cap = h/2
        raise ContactCouplingError('Mechanical energy-accounting search exhausted',
            dict(stage='mechanical_budget', attempts=attempts))

    def _chemical_step(self, state, duration, before, after, end_tau=None):
        initial = np.r_[state.chemicals, state.budgets]
        clocks, states = [state.tau], [initial.copy()]
        end_tau = state.tau+duration if end_tau is None else float(end_tau)
        requested = self.chemical_sample_times[(self.chemical_sample_times > state.tau)
                                              & (self.chemical_sample_times <= end_tau)]
        sampled_times, sampled_states = [], []
        if state.tau == 0 and np.any(self.chemical_sample_times == 0):
            sampled_times.append(0.); sampled_states.append(initial.copy())
        sample_index = 0
        def conductances(tau):
            if self.fixed_chemical_contacts:
                return self.permeability*self._initial_areas
            if tau <= state.tau:
                return self.permeability*before['areas']
            if tau >= end_tau:
                return self.permeability*after['areas']
            fraction = (tau-state.tau)/(end_tau-state.tau)
            return self.permeability*((1-fraction)*before['areas']+fraction*after['areas'])
        solver = None
        try:
            cls = {'Radau': Radau, 'BDF': BDF}[self.chemical_method]
            solver = cls(lambda t, y: self.chemistry.augmented_rhs(t, y, conductances),
                state.tau, initial, end_tau,
                jac=lambda t, y: self.chemistry.augmented_jacobian(t, y, conductances),
                rtol=self.chemical_rtol, atol=self.chemical_atol, max_step=self.chemical_max_step)
            while solver.status == 'running':
                if len(clocks) > 50000:
                    raise FloatingPointError('Chemical accepted-step budget exhausted')
                message = solver.step()
                if solver.status == 'failed':
                    raise FloatingPointError(message or 'Chemical solver failed')
                clocks.append(float(solver.t)); states.append(solver.y.copy())
                dense = solver.dense_output()
                while sample_index < len(requested) and requested[sample_index] <= solver.t:
                    sampled_times.append(float(requested[sample_index]))
                    sampled_states.append(dense(requested[sample_index]))
                    sample_index += 1
        except Exception as exc:
            raise ContactCouplingError(str(exc), dict(stage='chemistry',
                chemical_internal_times=np.asarray(clocks), chemical_internal_states=np.asarray(states),
                chemical_sample_times=np.asarray(sampled_times),
                chemical_sample_states=np.asarray(sampled_states).reshape((-1, len(initial))))) from exc
        values = np.asarray(states)
        sample_values = np.asarray(sampled_states).reshape((-1, len(initial)))
        checked = np.vstack((values, sample_values))
        record = dict(chemical_internal_times=np.asarray(clocks), chemical_internal_states=values,
            chemical_sample_times=np.asarray(sampled_times), chemical_sample_states=sample_values,
            chemical_nfev=solver.nfev, chemical_njev=solver.njev, chemical_nlu=solver.nlu)
        # Dense observations are scientific outputs too. Interpolation can
        # overshoot even when every accepted solver endpoint is physical.
        if not np.all(np.isfinite(checked)):
            raise ContactCouplingError('Chemical output contains nonfinite values',
                dict(stage='chemical_guard', **record))
        physical = checked[:, :self.chemistry.n_variables]
        bounds = self.chemistry.upper_bounds
        violation = float(max(0., np.max(-physical/bounds), np.max(physical/bounds-1)))
        budget = max(self.chemistry.budget_residual(y[:self.chemistry.n_variables],
            y[self.chemistry.n_variables:]-self._initial_budgets, self._initial_chemicals) for y in checked)
        record.update(chemical_physical_box_violation=violation, chemical_budget_residual=budget)
        if violation > 1e-12 or budget > 1e-9:
            raise ContactCouplingError('Chemical physical-box or amount-budget guard failed', dict(stage='chemical_guard', **record))
        return values[-1, :self.chemistry.n_variables], values[-1, self.chemistry.n_variables:], record

    def step(self, state, requested_mechanical_dt, *, mechanical_endpoint=None):
        if self._initial_areas is None:
            raise ValueError('Call initial_state before stepping')
        if not np.isfinite(requested_mechanical_dt) or requested_mechanical_dt <= 0:
            raise ValueError('Requested mechanical dt must be positive and finite')
        if abs(state.mechanical_time-self.clock_factor*state.tau) > 1e-12:
            raise ValueError('Chemical and mechanical clocks disagree')
        if mechanical_endpoint is not None:
            mechanical_endpoint = float(mechanical_endpoint)
            if not math.isfinite(mechanical_endpoint) or mechanical_endpoint <= state.mechanical_time:
                raise ValueError('Observation endpoint must be finite and after the current clock')
            requested_end = state.mechanical_time+float(requested_mechanical_dt)
            planned_end, _ = canonical_observation_endpoint(requested_end, mechanical_endpoint)
            if planned_end > mechanical_endpoint:
                raise ValueError('Requested interval passes the observation endpoint')
        self._frozen_chemicals = state.chemicals.copy()
        self._frozen_polarity = self._polarity(state.polarity).copy()
        before, after, mechanical = self._mechanical_step(state, float(requested_mechanical_dt))
        h = mechanical['accepted_dt']
        # The recorded mechanical clock is authoritative. Integrate to its
        # mapped chemical endpoint instead of accumulating h/rho rounding.
        native_end = state.mechanical_time+h
        native_chemical_end = native_end/self.clock_factor
        # An endpoint hint cannot rescue a genuinely nonadvancing accepted
        # step. Check native clocks before any observation canonicalization.
        if not native_chemical_end > state.tau or not native_end > state.mechanical_time:
            raise ContactCouplingError('Accepted interval cannot advance both clocks',
                dict(stage='clock', mechanical=mechanical))
        mechanical_end, endpoint_correction = native_end, 0.
        if mechanical_endpoint is not None and h == float(requested_mechanical_dt):
            mechanical_end, endpoint_correction = canonical_observation_endpoint(native_end, mechanical_endpoint)
        chemical_end = mechanical_end/self.clock_factor
        duration = chemical_end-state.tau
        interval_clock_residual = duration*self.clock_factor-h
        endpoint_clock_residual = mechanical_end-self.clock_factor*chemical_end
        if not chemical_end > state.tau or not mechanical_end > state.mechanical_time:
            raise ContactCouplingError('Accepted interval cannot advance both clocks',
                dict(stage='clock', mechanical=mechanical))
        if max(abs(interval_clock_residual), abs(endpoint_clock_residual)) > 1e-12:
            raise ContactCouplingError('Accepted interval exceeds the mechanical clock tolerance',
                dict(stage='clock', mechanical=mechanical,
                    mechanical_interval_clock_residual=interval_clock_residual,
                    mechanical_chemical_clock_residual=endpoint_clock_residual))
        try:
            chemicals, budgets, chemistry = self._chemical_step(state, duration, before, after, chemical_end)
        except ContactCouplingError as exc:
            exc.partial.update(mechanical=mechanical, geometry_before=before, geometry_after=after)
            raise
        target = self.polarity_target(after)
        polarity = (math.exp(-duration/self.law.tau_p)*state.polarity
            +(1-math.exp(-duration/self.law.tau_p))*target) if self.polarity_enabled else state.polarity.copy()
        self._polarity(polarity)
        energy0, moved = mechanical['energy_before'], mechanical['energy_after']
        after_chemistry = self.energy(after, chemicals, state.polarity)
        final_energy = self.energy(after, chemicals, polarity)
        work_chemistry, work_polarity = after_chemistry-moved, final_energy-after_chemistry
        work = work_chemistry+work_polarity
        prediction = h*mechanical['dissipation_rate']
        new_state = CouplingState(after['sites'].copy(), after['weights'].copy(), chemicals.copy(),
            budgets.copy(), polarity.copy(), chemical_end, mechanical_end)
        record = dict(mechanical=mechanical, geometry_before=before, geometry_after=after,
            energy_before=energy0, energy_after_mechanics=moved, energy_after_chemistry=after_chemistry,
            energy_after_polarity=final_energy, work_chemistry=work_chemistry, work_polarity=work_polarity,
            work_total=work, dissipation_prediction=prediction,
            energy_accounting_defect=final_energy-energy0+prediction-work,
            mechanical_energy_accounting_defect=moved-energy0+prediction,
            accepted_mechanical_dt=h, accepted_chemical_dt=duration, polarity_target=target,
            chemical_clock_roundoff_residual=duration-h/self.clock_factor,
            mechanical_interval_clock_residual=interval_clock_residual,
            mechanical_chemical_clock_residual=endpoint_clock_residual,
            mechanical_native_endpoint=native_end,
            mechanical_observation_endpoint=native_end if mechanical_endpoint is None else mechanical_endpoint,
            mechanical_endpoint_roundoff_residual=endpoint_correction,
            mechanical_endpoint_hint_supplied=mechanical_endpoint is not None,
            material_before=self.material_coefficients(state.chemicals),
            material_after=self.material_coefficients(chemicals), splitting='first-order Lie', **chemistry)
        return new_state, record
