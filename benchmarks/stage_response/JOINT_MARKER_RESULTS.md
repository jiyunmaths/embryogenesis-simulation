# Joint-marker ordering: inverse association is too rigid in the frozen model

**Seven evaluable litter/arm comparisons exceed the registered discrepancy
budget; the eighth is inconclusive because of near-tie sensitivity.** The
deterministic model gives perfect inverse NANOG/GATA6 ordering, whereas the
experimental association is consistently negative but weaker. The registered
global status is **inconclusive**, not a fully qualified eight-comparison result.
None of the seven evaluable comparisons passes.

This is an additional observable not used in fitting, evaluated on early data
after earlier response failures. It is not a blind discovery or a new independent
dataset, and it does not rescue the failed EPI-fraction predictions.

## What was compared

The [registered test](JOINT_MARKER.md) compares per-embryo Spearman correlation
between N and G in frozen omitted-litter model endpoints with correlation
between corrected-log NANOG/GATA6 in experimental ICM cells. All marker classes
are included; no concentration cut is used. Strictly increasing marker-specific
recalibration preserves ordinary ranks, so absolute concentration calibration
is not needed for this observable.

There are 26 experimental endpoint embryos (941 published ICM rows, including
one exact duplicate) and nine modeled starting-embryo populations, each followed
under two arms, giving 18 modeled endpoints. Four litters/four collection dates
are the replication units. Embryo correlations are averaged equally within
litter/arm. Starting and endpoint embryos are different individuals; neither
embryos nor cells are paired between model and experiment.

## Results

| Litter | Corrected stage | Arm | Experimental mean rho | Qualified model mean rho | Absolute difference |
|---|---|---|---:|---:|---:|
| 032514_R4 | R3, 64–90 cells | Control | −0.629 | −1.000 | 0.371 |
| 032514_R4 | R3, 64–90 cells | PD03_1 | −0.728 | Inconclusive | — |
| 041114_R5 | R5, 32–64 cells | Control | −0.604 | −1.000 | 0.396 |
| 041114_R5 | R5, 32–64 cells | PD03_1 | −0.393 | −1.000 | 0.607 |
| 051514_R3 | R3, 64–90 cells | Control | −0.683 | −1.000 | 0.317 |
| 051514_R3 | R3, 64–90 cells | PD03_1 | −0.630 | −1.000 | 0.370 |
| 072814_R3P | R5, 32–64 cells | Control | −0.680 | −1.000 | 0.320 |
| 072814_R3P | R5, 32–64 cells | PD03_1 | −0.500 | −1.000 | 0.500 |

Every evaluable difference exceeds the prespecified 0.20-rho budget. Individual
experimental embryos range from −0.830 to −0.287; none has perfect inverse
ordering. The direction of the relationship agrees, but its strength does not.

In the three litters with both modeled arms evaluable, modeled association is
unchanged by treatment. Observed treated-minus-control changes are +0.211,
+0.053 and +0.180. The other litter has an observed change of −0.099, so the
data do not support a universal direction of treatment-induced change.

## Qualification and sensitivity

All three solvers give identical raw endpoint correlations. Sixteen of eighteen
modeled endpoints pass all rank criteria; all experimental endpoints qualify.
The two excluded profiles are the treated starting populations of `032514_R4`.
Their raw rho is −1, but collapsing concentration near-ties within 1e-6 changes
rho to −0.91077 and −0.91668. These shifts exceed the registered 0.05 limit.
This is sensitivity to ordering within nearly coincident expression groups,
not a new solver-trajectory disagreement. Do not replace the raw statistic with
the more favorable collapsed value after seeing the result.

Because both profiles belong to one litter/arm, that comparison is inconclusive.
It is not silently dropped to claim a fully qualified result. The planned
complete-cohort MAE/bootstrap intervals and baseline summary are not computed
because the required eight comparisons are not all evaluable.

Sampling eight cells per embryo without replacement, 256 times, retains the
seven discrepancies: differences are 0.362–0.640. No subsample draw has undefined
correlation, and all embryos have at least eight cells. The same treated-litter
comparison remains excluded by original rank qualification. Removing the exact
duplicate changes the affected experimental litter mean by about 0.0010 and
preserves the seven failures and one inconclusive comparison.

## Structural interpretation

The reduced assay uses one evolving ligand F shared by all cells in an embryo:

$$
\tau_G\dot G_i=\frac{rF}{1+N_i^2}-G_i.
$$

At steady state with common positive rF,

$$
G_i=\frac{rF}{1+N_i^2}.
$$

This is strictly decreasing in positive N. Distinct N values therefore imply
perfect inverse ranks. The equations explain why model rigidity is plausible
without invoking a marker threshold. This is not a proof that every transient
trajectory must have rho=−1, nor that all sampled endpoints are exactly stationary.

This limitation concerns the **deterministic shared-ligand assay**, not
automatically the full spatial model. Cell-specific inputs, finite-time dynamics,
biological variation and measurement effects could weaken an observed
association. None is identified by this comparison. No independently calibrated
technical-noise model is available. Monotone-scale invariance does not remove
noise, cross-talk or normalization effects. Unmeasured noise cannot prove
agreement, and this discrepancy alone cannot disprove the underlying gene circuit.

## Verification and next decision

All **50 targeted tests pass**; scientific rank qualification has the two
failures listed above. Independent reconstruction with SciPy checks 80 profile
correlations (26 experimental plus 54 solver-specific model arrays), near-tie
qualification, nested litter means, and all 17 source/input pins. The analysis
takes 4.67 seconds and launches no new dynamics. Late outcomes remain closed.
Earlier fraction-fit and measurement-audit results are unchanged.

Close this saved-data test. Next ask whether an existing-parameter **transient**
can satisfy both EPI-fraction and joint-marker constraints. Register a refinement
of the existing clock/reception search before adding mechanisms, carrying the
mapping alternatives and explicit rank qualification. The rank observable would
then become a calibration constraint, not remain an unfitted validation outcome.
Preserve omitted-litter evaluation and the exploratory early-data scope; do not
fit arbitrary noise without independent information. The inconclusive rank case
alone does not justify another solver qualification loop.

Evidence: [runner](joint_marker.py), [independent reconstruction](review_joint_marker.py),
[tests](../../tests/test_joint_marker.py).
Outputs: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/joint-marker-v1/`
(`registration.json`, `result.json`, `profiles.npz`, `review.json`).
Result SHA-256: `da04c8588a4e1153dda00a65f61f532acf450084a0b5905734e6402b6633af17`.
