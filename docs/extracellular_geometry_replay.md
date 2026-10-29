# Regulatory chemistry on recorded dividing geometry

## Question and scope

Does the qualified amount-coordinate circuit remain numerically consistent when
driven by a recorded 16-to-32 geometry trajectory, and how much does the changing
geometry alter chemistry relative to a division-only reference?

Use the first 12 elapsed units of history 1101's accepted zero-noise inheritance
pilot, from physical time 258. Both original integration clocks are numerical
repeats of one existing history. The geometry was generated with feedback off;
new N/G/F chemistry never changes its mechanics. This is a prescribed replay,
not formation from a zygote, an extracellular spatial convergence test, or an
identity/inheritance claim. No GPU simulation or large field copy is needed.

## Declared geometry proxy

Associate one well-mixed extracellular compartment with each living cell, with
capacity E=0.1 V. Recover symmetric edge conductances from saved volumes and
the conservative operator: g_ij=V_i Delta_ij for i != j, averaging only the
roundoff-sized antisymmetric residual after checking conservation. This retains
the earlier contact-topology proxy; it does not represent measured interstitial
space, a membrane permeability, resolved fluid channels or cavity transport.

Contact graphs are saved every 0.3 time units. Volumes and division times are
also available at every abscission, but event contact graphs are not. Reconstruct
them explicitly as follows. Index a fixed set of 32 eventual daughters. For each
saved graph, let L partition a mother's extensive quantities between its future
daughters by the recorded actual daughter-volume fractions; existing daughters
map to themselves. Lift volumes by L V and edges by L g L^T. Linearly interpolate
these arrays between saved times. Add exact pre-event volume anchors, lifted
in the same way. At any time, C aggregates daughters that are still one living
mother: V=C V_leaf and g=C g_leaf C^T, with diagonal entries discarded. Thus
unborn sister edges are internal and do not transport between compartments.
At saved graph times this recovers the recorded graph; no birth contact is
claimed to have been directly observed.

At each recorded division, T retains other cells and replaces the mother with
its two daughters, using their recorded volume fractions. Transfer all three
amount vectors and cell-associated q/U with T. The event volume anchor uses
pre-division volume, so the control conserves volume as well as amounts rather
than reproducing the small phase-field abscission volume residual. Record the
relative difference from measured post-event volumes; require it below 1e-7.
E uses the same fractions. No partition noise or receptor synthesis is added.
This one-generation construction uses future observations for interpolation;
it is an offline reconstruction, not a causal forward geometry algorithm.

## Matched comparisons

Keep alpha=10, K=0.9, tau_G=tau_F=0.1, and the previously calibrated extended
exchange coefficient, without recalibration. Set bulk fraction theta=0.5;
q=E_initial and U=0.5 E_initial belong to cells and partition at division.
Theta is a declared illustrative choice, not an inferred clearance split.

For each geometry clock, use two initial states from the accepted history-1101
extended/fast frozen regulatory preparation: its initial near-uniform state and
its final patterned state. These are transplanted chemical preparations, not
states formed during this cleavage trajectory. Both clocks use the same fine
chemical preparation to isolate differences in geometry.

For each start, compare:

1. Recorded moving geometry, reconstructed as above.
2. Division-only geometry: hold initial lifted volumes and conductances fixed,
   but execute identical division times and transfer fractions. The splitting
   conserves each original edge across descendants, so identical daughters must
   reproduce a separate frozen 16-compartment reference after ancestry mapping.

On the refined source only, repeat moving references with every other contact
and volume snapshot (0.6 interval), retaining all exact event volume anchors.
This measures sensitivity to recorded sampling; it cannot establish convergence
below the original 0.3 interval or validate unobserved birth contacts.

## Numerical gates, observations and stopping rules

Register configuration and source/input hashes before runs. Use Radau and BDF
continuous-time amount references with rtol=1e-10, atol=1e-12. Split integration
at every interpolation knot and division. Save common 0.15-unit observations
and both sides of every event. No clipping or silent map normalization.

- Require positive finite states, solver max-log disagreement below 1e-5 and
  event A/B/Q/q/U/volume relative budget errors below 1e-10.
- Independently integrate concentration equations with explicit dilution and
  a running ligand source-minus-loss budget. Require max-log agreement below
  1e-5 and relative amount-budget error below 1e-8.
- Refine midpoint geometry steps 0.15, 0.075, 0.0375, 0.01875, landing on every
  knot/event. Require finest sampled max-log error below 0.001. Report all error
  ratios; irregular short event intervals prevent assuming a universal ratio.
- Require the division-only control to reproduce independent frozen 16-cell
  concentrations to max-log error below 1e-5, including identical daughters.
- Compare original versus refined source clocks at common samples after mapping
  concentrations to the 32 descendant labels: max-log error below 0.01.
- Treat 0.3-versus-0.6 snapshot max-log difference above 0.01 as a reconstruction
  sensitivity failure. Even a pass is only a downsampling check, not validation
  of missing sub-0.3 geometry.

Report continuous N/G/F deviations, log-N dispersion, observational N-high/
G-high/intermediate counts and birth-versus-end maternal profile retention.
Use the existing primary 0.2/0.8 thresholds and show 0.15/0.85 and 0.25/0.75
sensitivity. Counts are descriptive, and a 12-unit endpoint is not an attractor.
Report failures without changing gates, selecting another initial state or
extending the horizon. Complete all bounded comparisons to locate a failed
assumption, but do not advance to coupled mechanics on failed qualification.

An independent saved-data audit precedes acceptance. One history, no new
developmental histories; observations, cells and solver clocks are nested.
