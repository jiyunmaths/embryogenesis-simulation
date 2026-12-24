"""Explore a radial separation bias in the cleavage of exposed blastomeres."""

from unittest.mock import patch

import numpy as np

from benchmarks.oriented_division import biased
from embryo import live_cavity as lc


INNER_WALL_AREA = 1e-7
FIRST_WAVE_ADDRESS_LENGTH = 5


class OuterRadialCleavageMixin:
    """Bias the daughter separation axis of outer mothers from 32→64 onward.

    Use the existing oriented-division tensor with the unit vector from the
    embryo centre to the mother's volume centroid. The native split then
    chooses the axis and its sign, cuts the volume, and transfers amounts and
    polarity. The geometric rule leaves covered mothers available for a
    separate tangential-cleavage intervention.
    """

    def __init__(self, *args, outer_radial_cleavage=False, outer_radial_beta=1., **kwargs):
        if not np.isfinite(outer_radial_beta) or outer_radial_beta < 0.:
            raise ValueError("The outer radial cleavage bias must be finite and nonnegative")
        super().__init__(*args, **kwargs)
        self.outer_radial_cleavage = bool(outer_radial_cleavage)
        self.outer_radial_beta = float(outer_radial_beta)
        self.outer_radial_division_log = []

    def divide(self, plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids):
        args = (plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids)
        if not self.outer_radial_cleavage or self.outer_radial_beta == 0.:
            return super().divide(*args)
        mothers = {i: address for i, address in enumerate(addresses) if address in batch
                   and len(address) >= FIRST_WAVE_ADDRESS_LENGTH and fit["walls"][i] > INNER_WALL_AREA}
        if not mothers:
            return super().divide(*args)

        model_split = lc.split
        events = []
        time = self.snapshots[-1]["t"] if getattr(self, "snapshots", ()) else 0.

        def split(*split_args, **split_kwargs):
            model_cell = lc.ref.fast_power_cell
            directions = {}

            def orient(i, *cell_args, **cell_kwargs):
                cell = model_cell(i, *cell_args, **cell_kwargs)
                if cell is None or i not in mothers or not cell_kwargs.get("compute_moments"):
                    return cell
                covariance, radial = biased(cell["cov"], cell["vol_ctr"], self.outer_radial_beta)
                if radial is None:
                    return cell
                directions[mothers[i]] = radial
                return dict(cell, cov=covariance)

            # The next volume fit sees ordinary covariances and the actual
            # daughter generators chosen by the split.
            with patch.object(lc.ref, "fast_power_cell", orient):
                result = model_split(*split_args, **split_kwargs)

            new_addresses, generators = result[:2]
            indices = {address: i for i, address in enumerate(new_addresses)}
            # Body generators sit between the old cell slots and second daughters.
            body_slots = len(generators) - len(new_addresses)
            for mother, radial in directions.items():
                daughters = [mother + "0", mother + "1"]
                first = generators[indices[daughters[0]]]
                second = generators[indices[daughters[1]] + body_slots]
                difference = second - first
                separation = np.linalg.norm(difference)
                if separation <= 0.:
                    raise ValueError(f"Coincident daughter generators after radial split of {mother}")
                events.append(dict(t=time, mother=mother, daughter_addresses=daughters,
                                   cells_before=len(addresses), cells_after=len(new_addresses),
                                   beta=self.outer_radial_beta, radial_cosine=float(abs(difference @ radial) / separation),
                                   radial_fraction=float(abs(np.linalg.norm(second) - np.linalg.norm(first)) / separation),
                                   fit_completed=False))
            self.outer_radial_division_log.extend(events)
            return result

        with patch.object(lc, "split", split):
            out = super().divide(*args)
        for event in events:
            i, j = (out[0].index(address) for address in event["daughter_addresses"])
            event.update(fit_completed=True, daughter_wall_areas=out[6]["walls"][[i, j]].tolist())
        return out
