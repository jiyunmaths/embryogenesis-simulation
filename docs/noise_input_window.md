# Equal-duration early and late reference-input windows

Registered 13 November 2026, before window-probe integration. Parent crossover
and descriptive timing outcomes are already known; this is an exploratory,
model-internal intervention, not a held-out biological prediction.
[Machine-readable protocol](noise_input_window_protocol.json).

## Question and fixed design

Can the first half of a noisy reference history leave a host response after
replacement by noise-free input? Can the second half induce a response without
first-half exposure? Reuse the same 24 paired preparations, host sites, enclosed
and one-sided topologies, noise scales 300/100, and timesteps 0.00125/0.000625.
No new preparations, kinetics, seeds, mechanical model or fitting.

The reference tissues replay the qualified natural noisy and noise-free
trajectories with full ligand production, degradation and conservative exchange.
At every old-time Euler state a deterministic host probe reads the selected
reference-host ligand concentration. Probe secretion never changes references.
The host's G/N/R noise amplitudes are zero in every schedule:

| Schedule | 100 ≤ t < 200 | 200 ≤ t ≤ 300 |
|---|---|---|
| Full noisy | Noisy reference | Noisy reference |
| Noise-free | Noise-free reference | Noise-free reference |
| Early-only | Noisy reference | Noise-free reference |
| Late-only | Noise-free reference | Noisy reference |

The midpoint gives both restricted windows 100 units of noisy input. It is not
chosen from an individual donor transition and does not separate pre-transition
from post-transition input. The first update starting at 200 uses the replacement
signal. States remain continuous: no reset, interpolation, filtering, normalization
or smoothing. Record the switch state and both inputs. Save instantaneous input
at each observation and the old-time input used for its last integration step;
these differ at the switch. The readout at 200 precedes any replacement update.

## Readouts, controls and gates

Use the original fixed N/G/coactive/other bands from ten-unit G/N windows ending
at 200 and 300. Report every individual's band, band fractions and normalized
host G/N. At each topology/readout report paired differences: early minus
noise-free, late minus noise-free, early minus full, late minus full, early minus
late. A resolved signed contrast needs absolute mean at least 0.25 and larger
than two paired SE. These descriptive flags are not significance tests.

At 300 early-only has had 100 units of noise-free input after withdrawal.
Late-only is still receiving noisy reference input: it is an induction readout,
not a matched post-withdrawal retention assay. A retained early-only response
does not establish autonomous identity, because noise-free ligand still acts.

Full/noise-free control states and window means must reproduce the parent
deterministic probes within 1e-12; reference states, ligand and windows must also
replay within 1e-12. Require exact initial states/maps, exact all-step pre-switch
shams, and exact saved input selection. Finite/nonnegative concentrations and
bounded activity, reference ligand-budget residual ≤1e-10 and conservative
transport sum ≤1e-12 are separate numerical gates. Across timesteps require
maximum fraction difference ≤0.125, normalized mean G/N difference ≤0.05 and
identical resolved-contrast decisions. Individual band disagreements are
reported even if a fraction gate passes. No exact first-passage timing claim.

Preserve failures and null/mixed effects. Stop after this fixed matrix; no new
switch times or post-hoc smoothing. An independent saved-array reader reconstructs
maps, switch semantics, controls, readouts, signed contrasts, gates, sampled
ligand budgets and hashes without importing producer analysis or integrating.
Manufactured tests must cover switch boundaries, continuity, prefix equivalence,
noise independence, complete driver execution and detection of false results.

## Scope

The replication unit is the same 24 reused stochastic preparation families;
schedules, scales, topologies and steps add no independent histories. Reference
histories contain donor-host feedback and changes in mean/drift as well as noise.
This intervention cannot isolate ligand variance, independent neighbor noise,
endogenous coupled-tissue differentiation, calibrated timing, autonomous memory,
multigeneration inheritance or experimental identity. Results and immutable
receipts belong in a separate output directory; historical producers remain
unchanged.

Completed outcome: [assessment and numerical qualification](noise_input_window_assessment.md).
