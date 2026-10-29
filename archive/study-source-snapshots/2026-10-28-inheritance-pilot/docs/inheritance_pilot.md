# Registered 16-to-32 chemical inheritance pilot

Prepared 28 October 2026, before viewing pilot outcomes. This tests whether an
established chemical role survives one further generation. It does not test
biological lineage identity, full development at 32 cells, or a population rate.

## Source and controls

Use the accepted history 1101 feedback-off t=258 fine-clock checkpoint, selected
as the first numbered history, not by a new outcome screen. Keep the original
120-cubed grid, physical domain, kinetics, conservative area/distance transport,
phase carry and chemical compensation. One existing history, zero new histories.
No chemical reset, added growth, or change to mechanical coefficients.

Three conditions, each at dt=0.001875 and 0.0009375, start from the exact same
source arrays:

1. **No division:** continue the sixteen-cell tissue.
2. **Division, zero partition noise:** amount-conserving daughters inherit the
   mother concentrations up to measured-volume correction.
3. **Division, standard partition noise:** use the historical compensated
   daughter noise amplitude 0.001.

Resume each of the sixteen original mothers once. Sort the existing mother IDs;
their due times are elapsed 0.3+0.15*j for j=0,...,15. This imposed, staggered
schedule is an experimental intervention, not a prediction of the cell cycle.
The spindle uses the existing longest-axis rule, including its degeneracy rule.
Retain progressive ring constriction and all abscission checks. Daughters draw
the original cycle RNG values, then their future due times are set to infinity.
No daughter may divide again. Stop if all sixteen divisions have not resolved
by elapsed 12; never force abscission or substitute a split contact graph.

## Observation window and scientific quantities

Observe every 0.3 units through elapsed 60 (physical t=318). All divisions must
finish by elapsed 12, leaving at least 48 units of post-division evolution.
Late measurements use elapsed 48–60. Record each event's pre-division mother
chemistry and post-division daughter chemistry separately from later behavior.

Let z_i(t)=log(a_i(t))-mean_j(log(a_j(t))). A relative chemical role is high or
low when z exceeds +0.1 or lies below -0.1; otherwise it is unresolved. Report
sensitivity at 0.05 and 0.2. These are operational role scores, not assigned
fates. Daughter late roles use the mean z over the late window; retain the full
continuous scores and their variation rather than reporting labels alone.

Report: daughter agreement with the source mother and with her role immediately
before division; both/one/neither daughter agreement per mother; balanced
agreement across source-high/source-low mothers; mother/daughter concentration
changes; sibling score differences; and chemical contrast. Unresolved outcomes
remain in denominators and are reported explicitly. Compare the no-division
mother trajectories over the same physical window.

For a descriptive ancestry null, permute the sixteen source mother scores
among whole daughter families (9,999 fixed-seed permutations). For a separate
unrelated-cell comparison, match each late daughter to a daughter from another
family by standardized log volume and log transport strength; report sibling
versus matched-unrelated score differences. These dependent cells do not supply
new histories or a biological population confidence interval.

Freeze the actual thirty-two-cell geometry at elapsed 12 and integrate each
inherited chemical start for the same remaining 48 units on CPU. Compare with
its moving continuation: this tests subsequent context remodeling, not the
effect of geometry changes that occurred during cleavage. All compartments
evolve; no fixed chemical reservoir is introduced. DOP853/Radau agreement must
be <=1e-5 in log concentration at common observations. This is an explanatory
control within the original zero-basal kinetics, not general memory evidence.

No single retention percentage is designated proof of identity. Classify
survival, role retention/switching, noise sensitivity and moving/frozen context
dependence separately. A negative inheritance outcome is valid if numerical
gates pass. Neither immediate partition nor retained population SD alone counts
as inherited individual roles.

## Scoped implementation and numerical gates

The existing optimized mature backends remain unchanged and reject division.
A separate adapter reuses their count-generic geometry/force CUDA kernels with
PyTorch arrays and full float64 matrix adhesion. Active furrows, pressure
projection, occupancy partition and chemical partition use the existing
DevelopmentGpu routines. Its capability is restricted to feedback-off 16–32
cells. The original full-field representation is retained for this small pilot;
a local-field surrogate is not silently introduced.

- Check eight actual-state steps against the original developmental GPU and
  independent NumPy reference at the initial state, a live furrow at elapsed
  0.6, and the completed 32-cell state at elapsed 12 in the zero-noise paths.
  Use the existing prefix limits: phase/effective phase <=2e-5, chemical log and
  polarity <=1e-5, relative volume/operator <=1e-5. The original-GPU comparisons
  use those same limits. Preserve all state in these off-trajectory probes.
- Eight exact restored/uninterrupted steps at active and post-division states,
  including corrections, RNG, lineage and targets. Probes are not the resumed
  production endpoint. Explicit backend metadata prevents loading with an
  incompatible mature method.
- Every step: volume error <5%, radius >=4 grid intervals, zero clipping,
  dilution error <=2e-14, finite positive chemistry. Boundary occupancy <0.01
  and connected nondividing cells at observations. Check each new event for
  connected daughters, species/target amount jumps <=2e-14, measured occupancy
  volume jump <=1e-6 and represented occupancy jump <=1e-14.
- Compare same-physical-time trajectories at both clocks first through elapsed
  12, then through 60. Homologous chemical log/polarity errors <=0.01, relative
  volume <=0.005 and relative operator <=0.01. Permit at most sixteen reported
  observations straddling an abscission, with at most one-cell count difference;
  never compare unmatched cells by array position. Whole species-amount error
  <=0.005 and source-ancestor averaged chemical log error <=0.01 also apply
  during unmatched observations. Each mother's abscission time differs by
  <=0.05; matched daughter correspondence and axes must be retained. Final
  represented phase difference <=0.02. Late role classifications must agree
  between clocks at all three deadbands.
- Because feedback is off, zero/standard partition noise should not change
  geometry or division events at the same clock. Verify this comparison;
  chemistry can change polarity but polarity does not exert force here.

Run short segments for all conditions and require their gates before long
continuations. Stop and retain evidence on failure; do not widen tolerances,
substitute a history or automatically fall back to a different method.
Source/configuration/code hashes are pinned. Save compact histories, event
audits, active/12/final checkpoints and a rolling recovery checkpoint under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/inheritance-pilot`.
Use one coordinator on the GTX 1080 Ti; other work is not stopped. Completion
assessment and frozen controls are automatic; scientific acceptance additionally
requires review of saved evidence.
