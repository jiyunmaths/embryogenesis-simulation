# Held ligand needed for all 64 daughters to settle G-high

**51.012% of each daughter's t = 36 sham ligand** was the
smallest tested fraction that worked across all archived starts.
All 64 daughters stayed in the G-high band at every sampled
time and settled G-high in every variant. At 51.011%, daughter
`100011` still settled N-high in the fine-mechanics, primary-step
reduced replay. This brackets the common threshold between
51.011% and 51.012% at the tested resolution.

For the original states on the refined mechanical clock with the
halved chemistry step, **50.731%** was sufficient. At 50.730%,
`100011` still left G-high and settled N-high. The corresponding
threshold in the reduced replay was 50.737%. Both solvers
confirmed each adjacent dose pair in the full cohort.
[Common dose confirmation](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-partial-sham-terminal-dose-v1/comparison.json) ·
[Confirmation for each starting-state variant](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-partial-sham-terminal-dose-v1/per-start-confirmation.json)

| Daughter | First passing fraction across starts | Added percentage points above 45.6% |
|---|---:|---:|
| `000111` | 45.738–45.767% | 0.138–0.167 |
| `001110` | 46.438–46.497% | 0.838–0.897 |
| `100011` | 50.714–51.012% | 5.114–5.412 |

The limiting daughter was `100011` in all variants. At 51.012%
its sensed ligand was approximately 2.364 instead of 2.113 at
45.6%. The dose search kept every daughter at its original
t = 36 marker state and recorded volume at the start of the hold.
The preceding developmental trajectory was the 45.6%
partial-sham assay in every comparison.

The fixed-input G-high branch already exists at 45.6%. Increasing
the held ligand changes the basin containing the t = 36 marker
state. DOP853 and BDF identified the same adjacent grid points in
each start by following the trajectory until its marker coordinates
lay strictly on one side of the saddle in the ordering preserved
by reciprocal inhibition. Full integrations confirmed settling.
At 51.012% the last daughter settled by t = 72.65 using the
original rate and equilibrium tolerances. The 0.001-percentage-point
search grid gives within-start resolution. The larger spread
across starts comes from using marker states obtained with
different mechanical clocks, chemistry steps and reconstructions.
The 64 daughters are from one simulated tissue.
[Protocol](zygote_partial_sham_terminal_dose_protocol.md)
