"""A label-free epithelial contact-memory alternative for power-cell mechanics."""

from math import expm1, isfinite

import numpy as np


class EpithelialContactMemory:
    """Lower effective contact tension as a polar outer-cell contact matures.

    The graph's rim flag means both cells have exterior faces. It is a proxy
    for an apical junction, since it does not measure a shared exterior rim.
    Call update once on each accepted pre-motion graph, including before the
    pump turns on. The cue must be a continuous per-cell value in [0, 1].
    """

    def __init__(self, strength=.8, tau_form=.75, tau_decay=1.5):
        if not isfinite(strength) or not 0. <= strength < 1.:
            raise ValueError('Contact-memory strength must be in [0, 1)')
        if not all(isfinite(tau) and tau > 0. for tau in (tau_form, tau_decay)):
            raise ValueError('Contact-memory times must be positive and finite')
        self.strength = strength
        self.tau_form = tau_form
        self.tau_decay = tau_decay
        self.addresses = ()
        self.maturity = {}

    def update(self, addresses, graph, continuous_cues, dt):
        """Age extant bonds and let a separated bond decay in the same time units."""
        addresses = tuple(addresses)
        live = set(addresses)
        if len(live) != len(addresses) or any(set(a) - {'0', '1'} for a in live):
            raise ValueError('Expected distinct binary cell addresses')
        if not isfinite(dt) or dt < 0.:
            raise ValueError('Contact-memory timestep must be nonnegative and finite')
        cues = np.asarray(continuous_cues, dtype=float)
        if cues.shape != (len(addresses),) or not np.isfinite(cues).all() or np.any((cues < 0.) | (cues > 1.)):
            raise ValueError('Expected one finite contact cue in [0, 1] per address')
        cue = dict(zip(addresses, cues, strict=True))
        previous_addresses = set(self.addresses)
        previous_maturity = self.maturity
        parents = {a: next((a[:i] for i in range(len(a), -1, -1) if a[:i] in previous_addresses), None)
                   for a in addresses}

        observed = {}
        if graph is not None:
            for (a, b), rim in zip(graph.pairs, graph.rim, strict=True):
                if a not in live or b not in live:
                    continue
                if a == b:
                    raise ValueError(f'Contact graph lists a self-contact for {a}')
                pair = tuple(sorted((a, b)))
                observed[pair] = observed.get(pair, False) or bool(rim)
        # Maturity is intensive. A daughter contact can inherit its old
        # bond's maturity, but unrelated and sister bonds start at zero.
        # Only observed daughter contacts inherit a bond across division.
        old_live = {pair for pair in previous_maturity if pair[0] in live and pair[1] in live}
        form = -expm1(-dt / self.tau_form)
        decay = -expm1(-dt / self.tau_decay)
        updated = {}
        for pair in sorted(old_live | observed.keys()):
            a, b = pair
            ancestor_a, ancestor_b = parents[a], parents[b]
            inherited = 0.
            if ancestor_a is not None and ancestor_b is not None and ancestor_a != ancestor_b:
                inherited = previous_maturity.get(tuple(sorted((ancestor_a, ancestor_b))), 0.)
            rim = observed.get(pair, False)
            target = float(cue[a] * cue[b]) if rim else 0.
            rate = form if target >= inherited else decay
            value = inherited + rate * (target - inherited)
            if value > 1.e-12:
                updated[pair] = value
        self.addresses, self.maturity = addresses, updated

    def effective(self, tensions):
        """Apply a symmetric factor to cell-cell terms; cells precede cavity bodies."""
        result = np.array(tensions, dtype=float, copy=True)
        n = len(self.addresses)
        if result.ndim != 2 or result.shape[0] != result.shape[1] or result.shape[0] < n:
            raise ValueError('Contact tensions must be a square array containing the living cells')
        index = {address: i for i, address in enumerate(self.addresses)}
        for (a, b), maturity in self.maturity.items():
            i, j = index[a], index[b]
            factor = 1. - self.strength * maturity
            result[i, j] *= factor
            result[j, i] *= factor
        return result
