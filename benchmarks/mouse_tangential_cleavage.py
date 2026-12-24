"""Test tangential sister separation for covered blastomeres near the cortex."""

from unittest.mock import patch

import numpy as np
from scipy.spatial import HalfspaceIntersection, QhullError

from embryo import live_cavity as lc


INNER_WALL_AREA = 1e-7
FIRST_WAVE_ADDRESS_LENGTH = 5


def _nearest_cortex(i, sites, weights, normals, offsets, hint):
    """Return the smallest supporting-plane gap from this cell to the envelope."""
    other = np.arange(len(sites)) != i
    differences = 2. * (sites[other] - sites[i])
    lengths = np.linalg.norm(differences, axis=1)
    if np.any(lengths < 1e-8):
        raise ValueError("Coincident power-cell sites")
    contact_offsets = (np.sum(sites[other] ** 2, axis=1) - sites[i] @ sites[i]
                       - weights[other] + weights[i]) / lengths
    cell_normals = np.vstack((differences / lengths[:, None], normals))
    cell_offsets = np.r_[contact_offsets, offsets]
    polyhedron = HalfspaceIntersection(np.column_stack((cell_normals, -cell_offsets)), hint)
    slacks = offsets - np.max(polyhedron.intersections @ normals.T, axis=0)
    j = int(np.argmin(slacks))
    return max(float(slacks[j]), 0.), normals[j]


def _axes(covariance, normal, tie):
    """Return the native separation axis and the longest tangent-plane axis."""
    values, vectors = np.linalg.eigh(covariance)
    if values[-1] < 1.03**2 * max(values[0], 1e-18) or values[-1] - values[-2] < .01 * values[-1]:
        native = tie
    else:
        native = vectors[:, -1]
        if native @ tie < 0.:
            native = -native

    tangent_plane = np.eye(3) - np.outer(normal, normal)
    values, vectors = np.linalg.eigh(tangent_plane @ covariance @ tangent_plane)
    axis = tangent_plane @ vectors[:, -1]
    if values[-1] <= 1e-18 or values[-1] - values[-2] < .01 * values[-1]:
        axis = tangent_plane @ native
    if np.linalg.norm(axis) < 1e-12:
        axis = tangent_plane[:, np.argmin(np.abs(normal))]
    axis /= np.linalg.norm(axis)
    # Preserve the native orientation of 0 and 1 where the two axes agree.
    overlap = axis @ native
    if abs(overlap) < 1e-12:
        overlap = axis[np.argmax(np.abs(axis))]
    return native, axis if overlap >= 0. else -axis


class TangentialCleavageMixin:
    """Guide covered mothers within a cortex gap measured in equivalent cell radii.

    The band defaults to half a radius and starts at the 32→64 wave. The nearest
    envelope facet comes from the current fitted mother polyhedron. The gap is
    measured to that plane, and tangential refers to the daughter separation
    axis. Cleavage times, the centroid and displacement length, the volume cut,
    amount transfer, and polarity inheritance all use the host's split method.
    """

    def __init__(self, *args, tangential_cleavage=False, tangential_band=.5, **kwargs):
        if not np.isfinite(tangential_band) or tangential_band < 0.:
            raise ValueError("The tangential cortex band must be finite and nonnegative")
        super().__init__(*args, **kwargs)
        self.tangential_cleavage = bool(tangential_cleavage)
        self.tangential_band = float(tangential_band)
        self.tangential_division_log = []

    def divide(self, plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids):
        args = (plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids)
        if not self.tangential_cleavage:
            return super().divide(*args)
        mothers = {i: a for i, a in enumerate(addresses) if a in batch
                   and len(a) >= FIRST_WAVE_ADDRESS_LENGTH and fit["walls"][i] <= INNER_WALL_AREA}
        if not mothers:
            return super().divide(*args)

        model_split = lc.split
        observations = []

        def split(split_plan, *split_args, **split_kwargs):
            split_plan = dict(split_plan, tie_vectors=split_plan["tie_vectors"].copy())
            model_cell = lc.ref.fast_power_cell

            def orient(i, generators, weights, env_normals, env_offsets, *rest, **kwargs):
                cell = model_cell(i, generators, weights, env_normals, env_offsets, *rest, **kwargs)
                if cell is None or i not in mothers or not kwargs.get("compute_moments"):
                    return cell
                mother = mothers[i]
                try:
                    gap, normal = _nearest_cortex(i, generators, weights, env_normals, env_offsets, cell["hint"])
                except (QhullError, ValueError):
                    observations.append(dict(mother=mother, status="cortex_clearance_unavailable"))
                    return cell
                radius = float(np.cbrt(3. * cell["vol"] / (4. * np.pi)))
                event = dict(mother=mother, cortex_gap=gap, mother_radius=radius,
                             gap_over_radius=gap / radius, status="outside_band")
                observations.append(event)
                if gap > self.tangential_band * radius:
                    return cell
                native, tangent = _axes(cell["cov"], normal, split_plan["tie_vectors"][mother])
                event.update(status="guided", native_normal_cos=float(abs(native @ normal)),
                             guided_normal_cos=float(abs(tangent @ normal)))
                split_plan["tie_vectors"][mother] = tangent
                return dict(cell, cov=np.outer(tangent, tangent) * max(float(np.trace(cell["cov"])), 1e-12))

            # Limit the geometry substitution to the native split. The volume fit
            # that follows sees ordinary covariances and the new generator sites.
            with patch.object(lc.ref, "fast_power_cell", orient):
                return model_split(split_plan, *split_args, **split_kwargs)

        with patch.object(lc, "split", split):
            out = super().divide(*args)

        time = self.snapshots[-1]["t"] if self.snapshots else 0.
        for event in observations:
            event.update(t=time, cells_before=len(addresses), cells_after=len(out[0]))
            if event["status"] != "guided":
                continue
            mother = event["mother"]
            i = addresses.index(mother)
            daughters = [out[0].index(mother + suffix) for suffix in "01"]
            # Match the native split's amount tolerance and verify that the
            # daughter's volume targets sum to the original mother's target.
            np.testing.assert_allclose(out[2][daughters].sum(), vols[i], rtol=1e-12, atol=1e-12)
            np.testing.assert_allclose(out[3][daughters].sum(axis=0), amounts[i], rtol=1e-12, atol=1e-12)
            event.update(daughter_addresses=[out[0][j] for j in daughters],
                         daughter_volume_fractions=(out[2][daughters] / vols[i]).tolist(),
                         daughter_wall_areas=out[6]["walls"][daughters].tolist())
        self.tangential_division_log.extend(observations)
        return out
