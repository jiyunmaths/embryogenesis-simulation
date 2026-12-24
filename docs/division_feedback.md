# Does material feedback change organization during a complete division wave?

Registered 2026-11-05, before new trajectories. This is a targeted mechanism
test in **one reused developmental history (1202)**. Its positive association
after division motivated its selection; it is not an independent replication
or an estimate of a population rate.

## Question and matched design

In both completed whole-wave histories, contact correlation increased even
after daughters were collapsed into their 32 maternal families and the original
sister-family contacts were excluded. Cleavage and packing could cause this
without chemical feedback. Does N-dependent tension/adhesion change the increase?

All arms share the complete history-1202 material-branch checkpoint at t=16.2:
32 cells, intermediate regulatory profiles, no active furrows. Compare:

| Material feedback after entry | No further division | Complete 32-to-64 wave |
|---|---|---|
| ON: c_gamma=0.25, c_A=0.35 | Accepted control, reused by hash | Accepted wave, reused by hash |
| OFF: c_gamma=c_A=0 | New continuation | New continuation |

Polarity tension contrast chi=0 throughout; polarity evolution continues with
its existing unit chemical drive. This is a tension/adhesion feedback test.
The OFF intervention changes only the existing feedback specification at entry.
Chemistry, phase/carry, amounts/corrections/budgets, capacities, polarity,
geometry, native epochs, cell addresses and RNG states are preserved exactly.
No chemical reset or geometric relaxation is inserted before the run.

This is **feedback withdrawal at a common entry**, not development without
feedback from the zygote. The geometry retains its previous feedback history.
Switching coefficients may induce relaxation, so an OFF no-division arm is
required. The factorial comparison subtracts the common no-division change;
it does not erase prior history or prove biological sorting.

## Fixed schedule and measurement

Continue to t=24 at both existing clocks (dt=0.000234375 and 0.0001171875),
120 cubed grid, extent2.24, unchanged chemistry and mechanics. All 32 five-bit
mothers receive the same address-based schedule: first due16.5, spacing0.1,
seed1203064. Require all mothers to divide exactly once by20.7, all counts32–64
visited, no active final furrows. No growth, extra generations or regulatory
partition noise. Failure preserves evidence and stops; never extend time or
retime divisions to obtain a positive result. Observe every0.15.

Primary endpoint: Moran's I of **log family-mean N at t=24**, on the graph
collapsed to the same 32 entry families. Sum conductances between families,
remove within-family edges, and volume-weight N within each family *before*
taking logs. Exclude the same original maternal sister-family relationships
in all four arms. This avoids changing the kinship depth at32 versus64 cells.

The primary contrast is:

$$
J=(I_{\mathrm{ON,wave}}-I_{\mathrm{ON,no\ division}})
 -(I_{\mathrm{OFF,wave}}-I_{\mathrm{OFF,no\ division}}).
$$

Resolve an effect only if both clocks have the same sign and both absolute
contrasts exceed max(0.01, five times the larger numerical uncertainty).
Timestep uncertainty is the sum of absolute endpoint I discrepancies over
the four arms, preventing cancellation. Solver uncertainty is the largest,
over clocks, sum of each arm's maximum online-versus-reference I discrepancy.
All four independent reference endpoints contribute. Undefined I (uniform
chemistry/zero remaining graph) yields an inconclusive primary comparison,
not a positive result or a numerical failure.

Positive J supports a contribution of material feedback to wave-associated
contact organization; negative J indicates it reduces that organization.
Unresolved J gives no resolved contribution at this setting, not proof of
absence. Changing concentration or contacts can change I without cell sorting.
Report raw four-arm values and separate formation, shape and chemistry results.
Do not identify contact correlation with a new axis, cell motion, autonomous
identity or developmental fate.

Secondary descriptive readouts: all-cell and sister-excluded I, axis ratio,
conductance, log-N contrast, sustained profile onset/confirmation, full-wave
overlap and daughter retention. Failed individual-profile gates remain visible;
they cannot be promoted by passing an aggregate endpoint test.

## Numerical gates and execution

Keep the accepted memory-bounded optimized GPU backend unchanged. Before any
production path, validate all four actual OFF entry states: fingerprint differs
only in c_gamma/c_A, saved/restarted steps are exact, and eight-step prefixes
agree with the original force implementation. Record the actual coefficient
jump at withdrawal. Reuse existing64-cell memory-capacity evidence.

Each new no-division path has initial/final serial checkpoint probes. Each wave
also probes active early/middle/late furrows and counts40/48/56/64. Preserve
the full inherited t=0–24 history, conservative maps and amount accounting.
Independent chemistry references use Radau/BDF at rtol1e-12/1e-13,
atol=rtol/100, max_step0.0046875, with every native state and both sides of
each birth checked. Retain the existing online/reference, solver, budget,
physical, event, checkpoint and aggregate timestep limits without alteration.
These gates determine numerical acceptance separately from the sign of J.

Four new GPU paths run serially on the designated1080Ti; 16 new CPU references
use two single-thread workers. Four accepted ON paths and16 references are
reused by hash. One history is the scientific replication unit. No additional
history or sweep is queued automatically.

Code/config: [registered stage](../archive/study-runs/2026-11-05-division-feedback/).
Data: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/whole-generation-feedback-h1202`.
Expected runtime is approximately10–13hours including source/probe/reference
checks, conditional on GPU availability and all gates passing.
