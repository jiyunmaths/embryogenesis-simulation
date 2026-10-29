# Review: bounded online regulatory integration accepted

**The independent amount-reference method passes all registered checks**, as do
the online trajectories compared against it. Acceptance covers the declared
history-1101 window, physical time 258–270, with sixteen-to-thirty-two-cell
division, both starting preparations and both mechanical clocks. The new
reference method resolves the outstanding accuracy blocker for this bounded
online experiment. It does not retroactively accept either prior failed audit.

## Numerical evidence

All eight clock/preparation/tolerance cases pass, comprising sixteen reference
trajectories. Both original and tighter tolerances pass; no unfavorable setting
was dropped. Agreement is checked at every native geometry boundary and both
sides of every division, not only at the final state.

| Check | Maximum error | Unchanged limit |
| --- | ---: | ---: |
| Amount-form Radau versus BDF | 3.61e-7 | 1e-5 |
| Amount versus each saved Radau concentration reference | 2.97e-7 | 1e-5 |
| Original versus tighter tolerances | 2.66e-7 | 1e-5 |
| Online half-step chemistry versus new references | 6.88e-6 | 0.001 |
| Relative cumulative ligand-budget residual | 8.50e-15 | 1e-8 |
| Division amount/capacity error | 5.14e-16 | 1e-10 |
| Birth concentration log change | 1.91e-9 | 1e-7 |
| Actual birth-volume adjustment | 1.91e-9 | 1e-7 |

Concentrations and amounts remain positive and finite at accepted internal
steps and sampled native boundaries, without clipping. Previously passed
mechanical reproduction, CUDA preflight, online full/half-step, recorded-replay
and mechanical-clock checks were verified and retained. Full results and
per-method comparisons are in the [assessment](online_amount_reference_assessment.md)
and [JSON](online_amount_reference_assessment.json).

## Why the reference change helps

Concentration equations contain the dilution term involving the time derivative
of cell volume. On the saved piecewise-linear geometry, that derivative jumps
at every native step. The original reference crossed those jumps. Restarting
at each jump stabilized Radau, but left BDF sensitive to tolerance, with thousands
of multistep restarts.

The independent amount formulation uses the same chemistry and geometry but
has no explicit volume derivative. It integrates continuously within each
fixed-cell epoch and restarts only at the sixteen divisions. This avoids both
the discontinuous dilution coefficient and the need to reset BDF at every
native geometry step. Absolute tolerances are scaled by compartment volume to
preserve the requested concentration accuracy. The Jacobian and equations were
implemented independently in NumPy; no production Torch chemistry or old
concentration RHS was imported by the reference runner.

The agreement between two solvers and two formulations supports a numerical
reference-method explanation for the earlier discrepancy. It does not isolate
the contribution of each numerical issue, prove exactness of either solver or
validate the physical extracellular transport approximation. The new audit
supports the original online integration within its declared accuracy limits;
the GPU mechanics and chemistry did not need to be rerun or altered.

## Scientific interpretation

All sixteen new references agree cellwise with the online endpoint labels at
all three registered threshold pairs. Near-uniform preparations develop sixteen
N-high and sixteen G-high profiles. Patterned preparations start with nine
N-high and seven G-high mothers; their endpoint has eighteen N-high and fourteen
G-high daughters, with **32/32 retaining the initial maternal profile class**.
These near-uniform online outcomes now have numerical support under the new
reference audit, rather than relying only on descriptive agreement of labels.

This is **one reused history**, not sixteen independent embryos. Regulatory
states were transplanted into mature geometry. Geometry influences chemistry;
the regulatory circuit still has no feedback to mechanics or polarity. The
results establish conditional pattern formation and profile retention during
this short division window, not autonomous identity, irreversible commitment,
long-term inheritance or development from a zygote under these equations.
The earlier GM inheritance experiment has different preparations and duration,
so it remains an unmatched comparison.

## Execution and next step

The [first amount-reference attempt](online_amount_reference_recovery.md)
stopped on a division-map reconstruction difference of 2.22e-16. Computing
the second daughter fraction as the complement of the first restores the
saved conservative convention; the map check now demands exact equality.
All scientific settings and gates remain unchanged. The failed attempt and
its four completed fine-clock cases are preserved. Recovered fine-clock paths
differ from those completed paths by at most 2.24e-7 in log amount, within
the solver accuracy bound; this is not a claim of bitwise chemical reproduction.

Twelve focused tests pass, including the actual division-map regression. The
recovery verified 236 pinned source/input/reference files, ran eight CPU workers,
and completed calculation and assessment in **55.1 seconds**, on 29 October
at 08:47 America/New_York. Arrays and provenance are under the selected data4
output folder, `studies/online-regulation/amount-reference-recovery`. No GPU
or follow-on scientific job was launched.

The next scientific step is to declare a regulatory-to-mechanics coupling and
test it against a matched one-way/no-regulatory-feedback control. Keep this
accepted division window as the baseline, and test polarity separately rather
than attributing every geometric effect to chemical feedback. Longer runs
also require a checkpoint format that preserves the new regulatory state;
the experimental adapter's old checkpoint writer remains disabled.

[Registered method](online_amount_reference.md) ·
[Execution recovery](online_amount_reference_recovery.md) ·
[Prior failed native-boundary check](online_reference_check_review.md).
