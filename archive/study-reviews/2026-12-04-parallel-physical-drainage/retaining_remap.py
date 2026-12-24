"""A sealed-domain remap sensitivity for contact disappearances."""
import numpy as np


def distribute(capacity, weight, amount):
    """Apportion a water amount by weights while respecting remaining capacities."""
    available = np.maximum(0., capacity)
    assigned = np.zeros(len(weight))
    left = amount
    while left>1e-14:
        active = (available>0.)&(weight>0.)
        if not active.any():
            break
        want = left*weight[active]/weight[active].sum()
        take = np.minimum(want, available[active])
        assigned[active] += take
        available[active] -= take
        left = max(0., left-float(take.sum()))
    return assigned, left


class RetainingRemap:
    def __init__(self, native, geo, active, margin, age):
        self.native, self.geo, self.active, self.margin, self.age = native, geo, active, margin, age
        self.events = []
        self.retained = np.zeros(2)
        self.global_fallback_water = 0.
        self.max_residual = 0.

    def __call__(self, source, dest, amounts):
        placed, lost = self.native(source, dest, amounts)
        if not self.active() or not np.any(lost):
            return placed, lost

        # A lens is eligible only if its expanded radius respects the same
        # envelope margin as a contained lead pocket.
        allowed_radius = np.min(np.divide(dest.outer_base-self.margin, dest.outer_slope,
                                         out=np.full_like(dest.outer_base, np.inf),
                                         where=dest.outer_slope>1e-15), axis=1)
        capacity = np.maximum(0., allowed_radius)**3*self.geo.CAP_COEFF/(
            self.geo.VUNIT_FRACTION*dest.dry_volume)
        known = set(dest.pairs)
        orphaned = np.zeros(2)
        for k in np.flatnonzero(np.any(amounts!=0., axis=1)):
            a, b = source.pairs[k]
            if (a,b) in known or any((c.startswith(a) and d.startswith(b)) or (c.startswith(b) and d.startswith(a))
                                     for c,d in dest.pairs):
                continue
            water, salt = amounts[k]
            assert water>=0.
            share_cell = np.fromiter((c.startswith(a) or d.startswith(a) or c.startswith(b) or d.startswith(b)
                                      for c,d in dest.pairs), dtype=bool)
            distance_squared = np.sum((dest.xyz-source.xyz[k])**2, axis=1)
            # Regularization length is geometric and fixed across arms.
            weight = dest.areas/(distance_squared+.02**2)
            spare = np.maximum(0., capacity-placed[:,0])
            local_weight = np.where(share_cell, weight, 0.)
            deposit, left = distribute(spare, local_weight, water)
            fallback = left
            if left>1e-14:
                extra, left = distribute(spare-deposit, weight, left)
                deposit += extra
            if left>1e-12:
                raise ValueError(("Insufficient enclosed recipient volume", self.age(), a, b, water, left))
            if water>1e-14:
                ion_deposit = deposit*(salt/deposit.sum())
            else:
                allowed = spare>0.
                preference = np.where(allowed, local_weight, 0.)
                if preference.sum()==0.:
                    preference = np.where(allowed, weight, 0.)
                if preference.sum()==0.:
                    raise ValueError(("No enclosed salt recipient", a, b, salt))
                ion_deposit = salt*preference/preference.sum()
            placed += np.column_stack((deposit,ion_deposit))
            orphaned += (water, salt)
            self.global_fallback_water += fallback
            if water>=self.geo.WET:
                self.events.append(dict(t=self.age(), pocket=(a,b), water=float(water), salt=float(salt),
                                        recipients=int(np.count_nonzero(deposit)),
                                        largest_receiver_fraction=float(deposit.max()/water),
                                        nonlocal_water=float(fallback)))
        np.testing.assert_allclose(orphaned,lost,rtol=1e-12,atol=1e-12)
        residual = np.max(abs(placed.sum(axis=0)-amounts.sum(axis=0)))
        self.max_residual = max(self.max_residual, float(residual))
        np.testing.assert_allclose(placed.sum(axis=0),amounts.sum(axis=0),rtol=1e-12,atol=1e-12)
        self.retained += orphaned
        return placed, np.zeros(2)
