"""Exploratory size partition during radial division of outer blastomeres."""

from unittest.mock import patch

import numpy as np

from embryo import live_cavity as lc


INNER_WALL_AREA = 1e-7
FIRST_WAVE_ADDRESS_LENGTH = 5


class AsymmetricDaughterSizeMixin:
    """Give the smaller volume target to the inward daughter of radial cleavages.

    Starting at the 32→64 wave, take the native daughter generator distances
    to the embryo centre (the origin in the live-cavity solver). An outer
    mother's split qualifies when the radial distance difference is at least
    half of the separation between the daughter generators. The exploratory
    default targets are 40% for the inward daughter and 60% for the outward
    daughter. These values and their use at later cleavages are hypotheses.
    Niwayama et al. (2019, Fig. 2C) measured smaller inside cells at earlier
    stages: https://doi.org/10.1016/j.devcel.2019.10.012

    Chemical amounts follow the changed volume shares and so preserve the
    mother's initial concentrations. The native split's source/uptake rates,
    both halved at division, are kept. The resulting per-volume source/uptake
    rates can therefore differ between daughters. Native timing, axis, sites,
    lineage addresses and polarity inheritance are retained.
    """

    def __init__(self, *args, asymmetric_daughter_size=False, inward_daughter_fraction=.4,
                 min_radial_fraction=.5, **kwargs):
        if not 0. < inward_daughter_fraction < .5:
            raise ValueError("The inward daughter volume fraction must be between zero and one half")
        if not 0. <= min_radial_fraction <= 1.:
            raise ValueError("The radial fraction threshold must be between zero and one")
        super().__init__(*args, **kwargs)
        self.asymmetric_daughter_size = bool(asymmetric_daughter_size)
        self.inward_daughter_fraction = float(inward_daughter_fraction)
        self.min_radial_fraction = float(min_radial_fraction)
        self.asymmetric_daughter_size_log = []

    def divide(self, plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids):
        args = (plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids)
        if not self.asymmetric_daughter_size:
            return super().divide(*args)
        mother_slots = {address: i for i, address in enumerate(addresses) if address in batch
                        and len(address) >= FIRST_WAVE_ADDRESS_LENGTH and fit["walls"][i] > INNER_WALL_AREA}
        if not mother_slots:
            return super().divide(*args)

        model_split = lc.split
        events = []
        time = self.snapshots[-1]["t"] if getattr(self, "snapshots", ()) else 0.

        def split(*split_args, **split_kwargs):
            result = model_split(*split_args, **split_kwargs)
            new_addresses, generators, native_vols, native_amounts, new_rates, new_pol = result
            volume_slots = {address: i for i, address in enumerate(new_addresses)}
            # The with-cavity path leaves body generators between the old cell
            # slots and the appended second daughters. Volumes and amounts list
            # only cells, so skip these extra slots when reading daughter1.
            bodies_between = len(generators) - len(new_addresses)
            new_vols, new_amounts = native_vols, native_amounts
            for mother, i in mother_slots.items():
                names = [mother + "0", mother + "1"]
                slots = np.array([volume_slots[address] for address in names])
                daughters = generators[slots + np.array([0, bodies_between])]
                radii = np.linalg.norm(daughters, axis=1)
                separation = np.linalg.norm(daughters[1] - daughters[0])
                radial_difference = abs(radii[0] - radii[1])
                if not separation > 0. or not radial_difference > 0.:
                    continue
                radial_fraction = float(radial_difference / separation)
                if radial_fraction < self.min_radial_fraction:
                    continue

                if new_vols is native_vols:
                    new_vols, new_amounts = native_vols.copy(), native_amounts.copy()
                inward = int(np.argmin(radii))
                inward_slot, outward_slot = slots[inward], slots[1 - inward]
                fraction = self.inward_daughter_fraction
                new_vols[inward_slot] = fraction * vols[i]
                new_vols[outward_slot] = vols[i] - new_vols[inward_slot]
                new_amounts[inward_slot] = fraction * amounts[i]
                new_amounts[outward_slot] = amounts[i] - new_amounts[inward_slot]
                np.testing.assert_allclose(new_vols[slots].sum(), vols[i], rtol=1e-12, atol=1e-12)
                np.testing.assert_allclose(new_amounts[slots].sum(axis=0), amounts[i], rtol=1e-12, atol=1e-12)
                np.testing.assert_allclose(new_amounts[slots] / new_vols[slots, None],
                                           np.broadcast_to(amounts[i] / vols[i], new_amounts[slots].shape),
                                           rtol=1e-12, atol=1e-12)
                events.append(dict(t=time, mother=mother, cells_before=len(addresses), cells_after=len(new_addresses),
                                   daughter_addresses=names, inward_daughter=names[inward],
                                   daughter_generator_radii=radii.tolist(), separation=float(separation),
                                   radial_fraction=radial_fraction,
                                   native_volume_fractions=(native_vols[slots] / vols[i]).tolist(),
                                   target_volume_fractions=(new_vols[slots] / vols[i]).tolist(), fit_completed=False))
            if not events:
                return result
            self.asymmetric_daughter_size_log.extend(events)
            return new_addresses, generators, new_vols, new_amounts, new_rates, new_pol

        with patch.object(lc, "split", split):
            out = super().divide(*args)
        for event in events:
            slots = [out[0].index(address) for address in event["daughter_addresses"]]
            event.update(fit_completed=True, daughter_wall_areas=out[6]["walls"][slots].tolist())
        return out
