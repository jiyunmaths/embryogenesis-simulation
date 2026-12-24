"""Recover a failed post-cleavage fit without changing the requested geometry."""

from dataclasses import dataclass

import numpy as np


_SEED_SCALES = (1 / 8, 1 / 16, 1 / 32, 1 / 64, 1 / 128)
_MIN_INCREMENT = 2 ** -12
_MAX_TRIALS = 48


@dataclass
class _Division:
    addresses: tuple
    mother_slots: np.ndarray
    old_sites: np.ndarray
    old_weights: np.ndarray
    mother_centres: np.ndarray
    body_sites: np.ndarray
    body_ids: tuple
    body_water: np.ndarray
    t: float

    @property
    def daughter_slots(self):
        # Reused mother slots, then second daughters appended in batch order.
        return np.r_[self.mother_slots, len(self.old_sites) + np.arange(len(self.mother_slots))]

    def warm_weights(self, requested):
        n = len(self.old_sites)
        slots = np.r_[self.mother_slots, self.mother_slots]
        centres = np.vstack((self.mother_centres, self.mother_centres))
        weights = np.r_[self.old_weights[:n], self.old_weights[self.mother_slots], self.old_weights[n:]]
        weights[self.daughter_slots] = _preserve_power(
            self.old_weights[slots], centres, self.old_sites[slots], requested[self.daughter_slots]
        )
        return weights

    def seed_sites(self, requested, scale):
        first, second = np.split(self.daughter_slots, 2)
        half_separation = .5 * (requested[second] - requested[first])
        seed = requested.copy()
        seed[first] = self.old_sites[first] - scale * half_separation
        seed[second] = self.old_sites[first] + scale * half_separation
        return seed


def _preserve_power(weights, at, old_sites, new_sites):
    """Transport the additive Laguerre weights at specified spatial anchors."""
    return weights + np.sum((at - new_sites) ** 2 - (at - old_sites) ** 2, axis=1)


class DivisionFitRecoveryMixin:
    """Retry the first failed with-cavity division fit at its original targets.

    At the old mother centroid, give both daughter generators the mother's
    previous power distance. If that initialization fails at the requested
    sites, begin near the old generator with a small daughter separation and
    move the daughter generators toward their requested positions. Every trial
    fits the same daughter and cavity volumes. Other cells, cavity generators,
    and the envelope stay fixed. The caller subsequently runs its native
    enclosure guard on the fit, as for an ordinary successful division.
    """

    def __init__(self, *args, division_fit_recovery=True, **kwargs):
        super().__init__(*args, **kwargs)
        self.division_fit_recovery = bool(division_fit_recovery)
        self.division_fit_recovery_log = []
        self._pending_division_fit = None

    def divide(self, plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids):
        args = (plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids)
        if not self.division_fit_recovery or not self.nb or not batch:
            return super().divide(*args)
        slots = np.array([addresses.index(a) for a in batch], dtype=int)
        self._pending_division_fit = _Division(
            tuple(batch), slots, sites.copy(), self.full_fit["weights"].copy(),
            self.full_fit["vol_ctrs"][slots].copy(), self.body_sites.copy(), tuple(self.body_ids),
            self.body_water.copy(), self.snapshots[-1]["t"] if self.snapshots else float(self.lens_age),
        )
        try:
            return super().divide(*args)
        finally:
            self._pending_division_fit = None

    def solve_all(self, sites, lens_water, bounds, guess=None):
        division = self._pending_division_fit
        # Consume the context once, even if the ordinary solve succeeds. Any
        # later fit in the native cavity-enclosure guard remains untouched.
        self._pending_division_fit = None
        solve = super().solve_all
        fit = solve(sites, lens_water, bounds, guess)
        if division is None or fit is not None:
            return fit

        n = len(division.old_sites)
        daughters = division.daughter_slots
        unchanged = np.setdiff1d(np.arange(n), division.mother_slots)
        if (len(sites) != n + len(division.mother_slots) or len(division.old_weights) != n + self.nb
                or len(self.cell_vols) != len(sites) or not np.array_equal(sites[unchanged], division.old_sites[unchanged])
                or tuple(self.body_ids) != division.body_ids or not np.array_equal(self.body_sites, division.body_sites)
                or not np.array_equal(self.body_water, division.body_water)):
            raise RuntimeError("Unexpected compartment order or cavity change in the first division fit")

        event = dict(t=division.t, mothers=list(division.addresses), cells_before=n, cells_after=len(sites),
                     bodies=self.nb, status="failed", seed_trials=[], continuation_trials=[])
        self.division_fit_recovery_log.append(event)
        fit = solve(sites, lens_water, bounds, division.warm_weights(sites))
        if fit is not None:
            event.update(status="power_warm", fraction_reached=1., rel_volume_error=float(fit["rel_vol_err"]))
            return fit

        for scale in _SEED_SCALES:
            seed = division.seed_sites(sites, scale)
            fit = solve(seed, lens_water, bounds, division.warm_weights(seed))
            event["seed_trials"].append(dict(scale=scale, fitted=fit is not None))
            if fit is not None:
                break
        else:
            event["fraction_reached"] = 0.
            return None

        accepted_sites = seed
        fraction, increment = 0., .5
        for _ in range(_MAX_TRIALS):
            trial_fraction = min(fraction + increment, 1.)
            if trial_fraction == 1.:
                trial_sites = sites        # exact requested coordinate array
            else:
                trial_sites = seed.copy()
                trial_sites[daughters] += trial_fraction * (sites[daughters] - seed[daughters])
            warm = fit["weights"].copy()
            warm[daughters] = _preserve_power(warm[daughters], fit["vol_ctrs"][daughters],
                                             accepted_sites[daughters], trial_sites[daughters])
            trial = solve(trial_sites, lens_water, bounds, warm)
            event["continuation_trials"].append(dict(fraction=trial_fraction, fitted=trial is not None))
            if trial is None:
                increment *= .5
                if increment < _MIN_INCREMENT:
                    break
                continue
            fit, fraction, accepted_sites = trial, trial_fraction, trial_sites
            if fraction == 1.:
                event.update(status="continuation", fraction_reached=1., rel_volume_error=float(fit["rel_vol_err"]))
                return fit
            increment *= 1.5

        event["fraction_reached"] = fraction
        return None
