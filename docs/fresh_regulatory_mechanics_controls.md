# Matched mechanics during regulatory development

## Question and bounded stage

Does material feedback, polarity-dependent tension, or their combination change
the formation of contrasting regulatory profiles, contact organization, or shape
when chemistry and mechanics evolve together from a fresh zygote?

Continue the [registered developmental design](fresh_regulatory_development.md)
with **history 1201 only**. Reuse its accepted feedback-off pair and add six live
GPU trajectories: three branches at each of the two registered mechanics clocks.
The [tiny-input assay](fresh_regulatory_tiny_input_assessment.md) is complete;
its sensitivity result does not establish cell-specific reproducibility.

| Branch | N-dependent tension c_gamma | N-dependent adhesion c_A | Polarity tension chi |
| --- | ---: | ---: | ---: |
| Feedback off, reused | 0 | 0 | 0 |
| Material | 0.25 | 0.35 | 0 |
| Polarity | 0 | 0 | 0.35 |
| Combined | 0.25 | 0.35 | 0.35 |

All branches use the same unpatterned zygote, lineage-keyed random draws,
zero partition noise, chemistry, prescribed cell cycles and 0.3-unit coefficient
ramp. Use grid 120 cubed, domain half-width 2.24, t=0–24, observations every
0.15, and dt=0.000234375 / 0.0001171875. Require 31 completed divisions,
32 endpoint cells and no active furrows. Do not extend the window to obtain a
pattern. The material law reads continuous N; observed profile classes never
drive mechanics. Polarity has unit chemical drive. The accepted PyTorch/custom
CUDA solver, phase carry, progressive cleavage and birth maps are unchanged.

## Execution and acceptance

Run one GPU trajectory at a time, in material, polarity, combined order. After
each pair, run eight independent CPU integrations (Radau/BDF, rtol=1e-12/1e-13,
scaled atol=1e-14/1e-15, maximum step 0.0046875), two fresh single-thread workers
at a time. Both CPU settings come from the accepted reference recovery.
Reuse its validated streaming output and scoped diagonal-allocation adapter;
check every accepted internal state, retaining native outputs and worst-budget
witnesses. These are audits of chemistry on each branch's recorded moving
geometry. The GPU trajectories themselves have fully coupled live mechanics.

Before the next branch, require the original physical, conservation, restart,
force-prefix, online/reference, solver/tolerance and mechanics-clock gates.
Compare all six pairs among the four CPU references per geometry, not just
same-tolerance solver pairs. The independent saved-data review recomputes
profiles, budgets, graph spectra, transport conservation, formation, inheritance,
clock differences and branch contrasts. Numerical failure stops the stage;
preserve the data and do not change gates. Lack of formation is a valid outcome
when the numerical gates pass. Check initial state/random-input equality to
the baseline while allowing only the three declared feedback contrasts to differ.

Report threshold-sensitive profiles, formation during versus after division,
continuous chemical distributions, conductances, Moran I with and without sister
edges, and axis ratio. Report paired branch effects at both clocks alongside
the difference between those effects; these are descriptive contrasts, not a
new population significance test. An axis ratio or positive Moran I alone does
not establish a new axis or biological sorting. No new effect threshold is
introduced. Cell-specific trajectory or inheritance claims additionally require
their original lineage-resolved checks; aggregate acceptance cannot grant them.

## Storage and stopping boundary

All new arrays/checkpoints go to
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/fresh-regulatory-mechanics-controls`.
Each branch has separate paths, references and review. The root protocol pins
sources, preflight tests and the accepted baseline/input audits. Original failed
attempts remain unchanged. Six new numerical paths plus two reused paths are
**one independent history**, not eight biological replicates. Histories 1202
and 1203 are reserved and not queued by this stage. No new tiny-input sweep,
backend campaign, longer memory assay, or manuscript rewrite is included.
