# Conditional numerical check of stochastic enclosure

Registered 12 November 2026, before new study execution. The complete fixed
matrix is in [the protocol](noise_enclosure_numerics_protocol.json).

The parent enclosure result is promising, but its two-step comparison measures
population bands and its boundary corrections were not recorded. This follow-up
tests that result from **identical prepared physical states and intervention
sites**, without repeating or claiming to refine stochastic formation.

Select the first 24 original population indices eligible at both noise scales
300 and 100, using only saved time-100 sites. Reuse their full intracellular
state and ligand. Keep four branches: untouched, N copies on both sides, one
copy beside/one apart, and coactive copies on both sides. Original source
coefficients, graph rules, capacities and observation windows remain fixed.

The historical clipped Euler–Maruyama rule runs at h=0.0025, h/2 and h/4.
Original host/added-cell random streams retain their full 96-population shape
before selecting the subset. Brownian bridges split each original increment
into paired smaller increments. The h branch must reproduce the parent saved
states, ligand and window averages within 1e-12.

A fourth branch of numerical execution uses reflection of negative G/N/R
proposals at h/4. This is an explicitly different boundary policy: sensitivity
to it is reported separately from convergence of the historical clipped rule.
Neither law is a validated molecular reaction model. ERK projection is unchanged.

All executions record component-specific negative proposals and corrections,
ERK boundary hits, full states/ligand every unit, window means over 190–200 and
290–300, and ligand production/loss budgets from the common post-insertion
reference. Symmetric edge exchange must conserve total ligand over active cells.

The fixed subset resolves fractions only in steps of 1/24. Registered checks
permit at most 0.125 difference in host-loss or whole-population band fractions
and 0.05 in mean bound-normalized host G/N between h/2 and h/4. The same limits
apply separately to reflection sensitivity. These are coarse conditional
effect checks, not precise switching-rate convergence. Parent replay, exact
starts/maps, finite physical states and ligand budgets are also mandatory.
Individual paired disagreement counts and continuous host responses remain
visible even if their population means agree.

The qualitative effect must be assessed independently of numerical acceptance:
enclosed minus one-sided host loss at 300 must be at least 0.25, with untouched
and coactive-neighbor control losses at most 0.125. Leaving the N-dominant band
is not necessarily entering the G-dominant band. All four activity bands are
reported using the original cuts.

An independent saved-array reader reconstructs every acceptance decision, count,
budget, start/map constraint and source/artifact hash without importing producer
analysis or running another integration. The matrix stops after these four
executions. No mechanics, division, experimental fitting or new developmental
history is added. Failure is retained and does not authorize a larger sweep.
