# Developmental GPU acceleration: assessment

Both isolated methods pass the registered engineering screen on the GTX1080Ti.
The combined candidate achieves **1.180–1.259x checked-step speedup** across
eight starting contexts at two clocks. These are existing states from one
history, not eight independent embryos. Three timing rounds alternate arm
order after the first baseline. Restore, output, spatial comparison and
checkpoint replay are excluded from step timings; no complete-study speedup
was measured. Speedup is the median of three paired ratios; the millisecond
columns show separate medians, so their ratio can differ slightly.

| Starting state | Clock | Baseline ms/step | Combined ms/step | Speedup |
| --- | --- | ---: | ---: | ---: |
| initial, 32 cells | fine | 96.32 | 81.41 | 1.180x |
| active-mid, 38 cells | fine | 178.72 | 143.33 | 1.247x |
| active-late, 53 cells | fine | 238.74 | 196.00 | 1.218x |
| count64, 64 cells | fine | 185.25 | 156.94 | 1.180x |
| initial, 32 cells | refined | 94.13 | 79.34 | 1.189x |
| active-mid, 38 cells | refined | 175.53 | 139.25 | 1.259x |
| active-late, 53 cells | refined | 230.26 | 188.78 | 1.227x |
| count64, 64 cells | refined | 176.72 | 148.49 | 1.185x |

The active entries can complete a birth during warmup, so cell counts in the
table describe the saved starting checkpoints. The original timestep,
float64 phase carry and regulatory/chemical corrections, equations,
conservative transport, division rules and every-step failure checks remain.

## Numerical agreement

Maximum sampled chemical log discrepancy: **1.78e-15**.
Maximum legacy chemical log discrepancy: **2.22e-16**.
Relative volume and transport discrepancies: **0**
and **0**. Absolute polarity discrepancy:
**3.61e-16**. Maximum visible/effective phase differences:
**3.47e-18 / 6.83e-12**.

The extended comparisons span t=18–18.12 (512 fine/1024 refined steps),
including actual births. Discrete IDs, birth order, active-parent sets and
birth times match. Each distinct candidate checkpoint restores exactly and
reproduces eight additional checked steps, including carry, regulatory
amounts/corrections, source/loss budgets, random states and native geometry
epochs. Initial component/isolation tests: **24 passed on the actual GPU**.

Two additional 64-step feedback-OFF controls pass at32 and64 cells. One uses
the interrupted history1203's preserved t=20.7 checkpoint; the other uses
history1202 after the complete division wave. These are numerical context
checks, not new scientific histories or repeated timing trials. Their single
paired timings are excluded from the speedup range above.

This is short-path numerical agreement against the retained qualified
implementation, not bitwise equivalence between implementations. Exact replay
means that the candidate reproduces its own continuation. The saved-result
audit independently recomputes timing ratios and error maxima and verifies
pinned source hashes; the execution-level GPU comparisons and replay are not
rerun by that read-only audit.

## Scope and use

The candidates are opt-in implementations in
`archive/benchmarks/2026-11-06-development-speed/`. They support the tested
whole-generation material-feedback setting, including nonconstant adhesion
and active cytokinesis. The component tests additionally cover zero adhesion
contrast. Polarity-tension contrast is zero in the moving comparisons. No
whole-development or independent-history qualification is inferred.

Use the combined candidate for the next explicitly declared acceptance window;
retain the baseline reference. Original production modules and old checkpoints
are unchanged, and no scientific job was resumed. The stopped history1203
study retains its t=20.7 periodic checkpoint; preserve its pinned backend and
record any future method transition explicitly.

These changes reduce calculation time moderately. Larger gains will require
reducing spatial work (local cell grids) or the number of accurate timesteps
(a different integrator), with conservation and trajectory checks. Do not
discard phase carry or loosen failure gates to increase throughput.

Data: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/2026-11-06-development-speed`. See [registered design](development_speed_benchmark.md) and
[machine-readable assessment](development_speed_assessment.json).
