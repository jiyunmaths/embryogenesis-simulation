"""Integrate ERK exposure with the full live hybrid marker and ligand system."""

from contextlib import contextmanager
from unittest.mock import patch

import numpy as np

from benchmarks import mouse_blastocyst_erk_exposure as replay
from benchmarks import mouse_blastocyst_mechanics as mechanics
from embryo import pocket_body as pb


class ExposureDynamics:
    """Extend the native marker, ligand and budget ODE with one state per cell."""

    def __init__(self, net, clock_scale, native_rhs, native_jacobian):
        if not isinstance(net, pb.RoutedNetwork) or not np.all(np.asarray(net.gain) == 1.):
            raise ValueError("Live ERK requires the native routed, untreated ligand circuit")
        self.net = net
        self.clock_scale = clock_scale
        self.native_rhs = native_rhs
        self.native_jacobian = native_jacobian
        self.cells = np.arange(net.n)
        self.gata = self.cells + net.n
        self.ligand = slice(2 * net.n, 2 * net.n + net.m)
        self.native_size = self.ligand.stop + 3
        self.exposure = self.cells + self.native_size
        self.sense = net.sense / net.capacities[None, :]
        self.tau_g = net.parameters["tau_g"]
        self.tau_exposure = replay.EXPOSURE_TIME

    def raw_signal(self, state):
        return self.sense @ state[self.ligand]

    def terms(self, state):
        nanog = state[:self.net.n] / self.net.volumes
        saturation = 1. / (1. + nanog**2)
        production = (self.net.volumes / self.tau_g) * saturation
        if self.clock_scale > 1.:
            speed, speed_n, speed_g = mechanics.maturation_clock(
                state, self.net.volumes, self.clock_scale)
        else:
            speed, speed_n, speed_g = 1., 0., 0.
        return nanog, saturation, production, speed, speed_n, speed_g

    def rhs(self, state):
        raw = self.raw_signal(state)
        difference = state[self.exposure] - raw
        _, _, production, speed, _, _ = self.terms(state)
        derivative = self.native_rhs(self.net, state[:self.native_size])
        derivative[self.gata] += difference * production * speed
        return np.r_[derivative, -difference / self.tau_exposure]

    def jacobian(self, state):
        difference = state[self.exposure] - self.raw_signal(state)
        nanog, saturation, production, speed, speed_n, speed_g = self.terms(state)
        # Differentiate with respect to marker amounts. The clock depends on
        # both markers, even though exposure changes only the GATA6 input.
        production_n = -2. * nanog * saturation**2 / self.tau_g
        gata_gain = production * speed
        result = np.zeros((state.size, state.size))
        end = self.native_size
        result[:end, :end] = self.native_jacobian(self.net, state[:end])
        result[self.gata, self.cells] += difference * (production_n * speed + production * speed_n)
        result[self.gata, self.gata] += difference * production * speed_g
        result[self.gata, self.ligand] -= gata_gain[:, None] * self.sense
        result[self.gata, self.exposure] = gata_gain
        result[self.exposure, self.ligand] = self.sense / self.tau_exposure
        result[self.exposure, self.exposure] = -1. / self.tau_exposure
        return result


class LiveERK:
    """Activate the ERK filter at a shared developmental boundary."""

    def __init__(self, model, start=9.125):
        self.model = model
        self.start = float(start)
        self.previous = {}
        self.last_end = None
        self.trace = []

    @contextmanager
    def installed(self):
        # ExploreCavity adds the adaptive clock inside grn_step. Its integrator
        # then calls this wrapper with both native derivative hooks in place.
        native = pb.ref.integrate_grn_interval

        def integrate(net, y0, t, dt, sample_step, clock):
            if t < self.start:
                if t + dt > self.start:
                    raise ValueError("ERK start must align with the mechanical step")
                return native(net, y0, t, dt, sample_step, clock)
            return self._integrate(native, net, y0, t, dt, sample_step, clock)

        with patch.object(pb.ref, "integrate_grn_interval", integrate):
            yield self

    def _integrate(self, native, net, y0, t, dt, sample_step, clock):
        native_rhs = pb.ref.augmented_rhs
        native_jacobian = pb.ref.augmented_jacobian
        dynamics = ExposureDynamics(net, float(self.model.o["clock"]), native_rhs, native_jacobian)
        addresses = tuple(self.model.grn_addresses)
        if len(addresses) != net.n or len(set(addresses)) != net.n or y0.size != dynamics.native_size:
            raise ValueError("Misaligned live ERK addresses or augmented state")
        if self.last_end is None:
            if t != self.start:
                raise ValueError("Missing shared ERK starting interval")
            initial = dynamics.raw_signal(y0)
        else:
            if t != self.last_end:
                raise ValueError("Live ERK intervals must be contiguous")
            parents = [name if name in self.previous else name[:-1] for name in addresses]
            counts = {name: parents.count(name) for name in self.previous}
            if set(parents) != set(self.previous) or any(
                    counts[name] != (1 if name in addresses else 2) for name in self.previous):
                raise ValueError("Live ERK must transfer exposure through binary divisions")
            initial = [self.previous[parent] for parent in parents]
        combined = np.r_[y0, initial]
        with patch.object(pb.ref, "augmented_rhs", lambda _net, state: dynamics.rhs(state)), patch.object(
                pb.ref, "augmented_jacobian", lambda _net, state: dynamics.jacobian(state)):
            times, trajectory = native(net, combined, t, dt, sample_step, clock)
        final_exposure = trajectory[dynamics.exposure, -1]
        if np.any(~np.isfinite(final_exposure)) or np.any(final_exposure < -1e-10):
            raise RuntimeError("Invalid live ERK exposure state")
        self.previous = dict(zip(addresses, final_exposure.tolist(), strict=True))
        self.last_end = float(t + dt)
        self.trace.append(dict(t=self.last_end, addresses=list(addresses),
                               exposure=final_exposure.tolist()))
        return times, trajectory[:dynamics.native_size]
