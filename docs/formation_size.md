# Does formation depend on cell number?

This bounded experiment compares 8, 16 and 32 initially identical cells at fixed
kinetics, following the qualified [random-cue formation matrix](formation_refinement_assessment.md).
The [prospective protocol](formation_size_protocol.json) fixes all new conditions
before inspecting their trajectories. The already known 16-cell subset is reused
exactly, including both numerical methods; it is not a new cohort.

## Question and preparation

Does sustained opposing G/N contrast form at different cell numbers under the
same cue-generation law, and how does the full final population mix change?
The two cue amplitudes are 3% (transport contexts differed at 16 cells) and 10%
(both contexts formed there). There are twelve seed families, 11001–11012.
For each seed, PCG64 generates 32 standard normal values. An n-cell preparation
uses the first n values, centered using that preparation's own mean:

$$
w_i=1+\sigma\left(z_i-\frac{1}{n}\sum_{j=1}^{n}z_j\right).
$$

The mean gain is one at every size. No realized-standard-deviation rescaling,
clipping, rejection/redraw or selection of future high/low cells is permitted.
The raw prefixes are paired across sizes; the centered gains need not match
because their means differ. The expected variance after centering is
$\sigma^2(1-1/n)$. Increasing n also changes the opportunity for extreme values;
these are declared features of this finite-population comparison, not controlled
away after the result. Record realized gain spread and extrema for every draw.

Keep every cell capacity at one, local undirected-ring conductance at 0.0825,
and shared ligand-pool capacity at n. Thus this changes the population/domain
size. It does **not** refine a fixed-volume continuum, grow the same embryo,
or introduce division. Local degree remains two. Local and shared branches at
a given size use exactly the same gains and full evolving ligand dynamics.

All preparations start from uniform G/N/R/E and ligand. Apply the reception cue
on 0–10, then restore gain one and continue through 100. The late interval is
80–100. Both normalized G and N ranges must exceed 0.001 and their covariance
must be negative at every late observation to count as formed. Retain the
existing N-dominant, G-dominant, coactive and other activity regions, and report
all final continuous profiles. These regions do not define biological lineages.

## Fixed numerical and reporting gates

Use the existing analytic-Jacobian BDF and Radau implementations and tolerances,
0.25 maximum step and observation spacing. Require physical bounds, ligand
amount budgets, exact prefix/suffix handoff, matched gains, zero-control
uniformity, and agreement of paths, positive log paths, formation and activity
bands. The previous limits remain unchanged. Both methods run every condition.
No new backend or kinetics is introduced. All previous pinned producers remain
unchanged; the thin wrapper calls the existing parameterized assay.

Each size represents 100 trajectories / 200 segments. The 16-cell paths are
referenced by verified symlinks. The new sizes require 200 trajectories / 400
segments. Use two single-thread workers. In total, evaluate 300 trajectories /
600 segments. Reconstruct the scientific summaries and numerical gates in a
separate saved-array audit, without calling the model or a solver.

Report formation counts with Wilson intervals, the full four-band composition,
continuous normalized G/N scatter and per-seed paired size contrasts. The unit
is a **random preparation** (twelve paired seed families), not a cell, solver
method or independent developmental history. An observed size dependence can
reflect graph size, different extremes and discrete sampling; it is not proof
of a single causal component. Similar fractions would not establish proportion
regulation: restoration after an addition/removal perturbation is a separate test.
No experimental outcomes, optimization, roots or fitted parameters are used.

Stop after this registered matrix and report failures. No post-outcome seed,
amplitude, size, tolerance or duration expansion is authorized by this protocol.
