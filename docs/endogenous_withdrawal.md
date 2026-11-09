# Does an established chemical difference survive removal of its initiating bias?

## Question and scope

The [finite-pool formation test](endogenous_pair.md) produced large opposing
G/N differences with intracellular self-activation under a maintained sensing
bias. The same model lost a tiny transient receptor difference under equal
sensing. These observations do not establish whether the bias is needed after
large differences have formed. This paired withdrawal test asks that question
without changing intracellular kinetics, secretion, degradation or initial
ligand supply.

This is a two-cell chemical comparison, not a developmental history, a spatial
pattern, biological fate commitment or inheritance experiment. The simulated
activities are observed directly, normalized by their production bounds; no
antibody-intensity map or experimental data are fitted. Late Saiz outcomes and
reserved reporter outcomes remain closed.

## Fixed preparation and paired intervention

[Configuration](endogenous_withdrawal_config.json),
[shared CPU assay framework](../embryo/frozen_assays.py),
[unchanged circuit equations](../embryo/tristable.py).

Reuse the accepted formation study's raw time-100 endpoints under gamma=+0.03
and gamma=-0.03. For every intracellular arm and numerical variant, copy its
own saved endpoint into both continuations. Do not use a polished equilibrium,
average endpoints across solvers, reset ligand, or redistribute cell states.
All nine physical coordinates and both cumulative production/loss coordinates
are continuous across the intervention. The budget origin remains F(0)=0.066
at the start of the formation study.

The starting trajectories passed the preceding late-contrast screen in the
self-activation arm but did not meet strict endpoint stationarity. Thus this
protocol tests withdrawal at a declared elapsed time, not withdrawal from an
exact equilibrium. The ablation is a matched numerical and circuit reference;
its time-100 preparation lacks resolved contrast and cannot establish loss of
a memory it never formed.

For each saved preparation run two conditions:

| Continuation | Sensing coefficients after restart | Other state changes |
| --- | --- | --- |
| Maintained bias | S1=(1-gamma)F, S2=(1+gamma)F, original gamma=+/-0.03 | None |
| Bias withdrawn | S1=S2=F, gamma=0 | None |

Removal equalizes receptor input weights. The shared ligand remains endogenous
and evolving; it is not clamped or removed. Each original input was 3% from
the mean, or a 6% difference between cells. Mirrored preparations exchange cell
labels; they are controls, not independent replicates.

Follow each continuation for exactly 100 additional model time units, with
401 observations and maximum internal step 0.25. Retain both intracellular
self-activation settings and the four BDF/Radau tolerance variants of the
formation study. Budget: **32 integrations and 32 one-shot physical endpoint
root calls**, zero new histories, fits, experimental datasets or GPU runs.
There are no new root seeds, parameter changes or horizon extensions.

## Outcomes declared before execution

For each cell pair define

$$
d_G=(G_1-G_2)/2.202,\qquad d_N=(N_1-N_2)/1.856.
$$

The starting split is eligible for a retention interpretation only if both
absolute differences exceed 1e-3 and their signs are opposite. Retention over
the final 20 time units requires both differences to remain above that same
threshold, opposite to one another and in their original orientations at every
saved observation. Report the signed final differences and continuous final
and late-minimum contrasts relative to each eligible starting difference.
The threshold is an operational chemical-contrast screen, not a fate label.
Small residual contrast must not be described as unchanged memory.

- If the eligible split is retained after withdrawal and a nearby stable split
  equilibrium is verified at gamma=0, report conditional persistence without
  maintained unequal sensing under this shared-pool coupling.
- If it fades after withdrawal while the maintained control retains it, report
  ongoing dependence on unequal sensing over this preparation and window.
- If neither branch retains it, or numerical checks fail, leave the comparison
  unresolved. Do not compensate by extending the run or tuning parameters.

A retained split may still depend on cell-cell ligand communication. This
intervention does not isolate cells or remove the endogenous ligand loop;
it cannot establish autonomous single-cell commitment. A stable uniform state
and a stable unforced split would demonstrate local coexistence at the same
parameters, not a global map of all attractors.

## Numerical and provenance gates

Pin the parent protocol, summary, compact paths, completed status and independent
review before reading endpoints. Verify accepted source-case membership and
exact arm, model, coefficient and solver matching. Parent source snapshots
remain historical; current code is pinned separately. Never require changed
current framework files to equal an older source revision.

Carry all eleven coordinates exactly from the selected parent variant into
both continuations. Record parent time and use an elapsed continuation clock;
the new global time interval is 100--200. Check continuity at elapsed zero,
physical bounds, finite accepted internal states, monotone cumulative budgets,
and the original global identity F-F(0)-P+D=0. The maintained branch must
replay the parent endpoint RHS. At withdrawal only the two ERK derivatives
may jump; the other physical and cumulative-budget derivatives must agree
to 1e-12.

Retain the preceding path-agreement gates: normalized coordinate discrepancy
at most 1e-7, eligible positive-log discrepancy at most 1e-5, four-variant root
discrepancy at most 1e-7 and cell-exchange discrepancy at most 1e-7. Budget
error must remain at most 1e-9. Raw physical endpoints use absolute and relative
RHS limits 1e-8; polished roots use 1e-10, Jacobian error at most 1e-8 and
root movement at most 0.05 of coordinate bounds. Verified roots may be stable
or unstable; scientific outcomes are not numerical failures. Analyze the
physical nine-state Jacobian without the two budget coordinates. Retain the
uniform-mode check only where equal sensing and equal cell states permit it.

One report and an independent saved-data audit close the test. A finite-window
outcome and a nearby equilibrium remain separate evidence even if both agree.
No production mechanics, GPU backend or developmental regulator is promoted
by this isolated chemical comparison.

## Result: established differences persist without unequal sensing

The registered 32-run comparison completed on 9 November 2026 in 7.69 seconds.
All numerical consistency and root-discovery gates pass. The independent
saved-array audit passes **3,039 checks with zero discrepancies**, without
additional integrations or root searches.

The following values use the tighter Radau continuation. Mirrored preparations
exchange the signs and cell labels while preserving the magnitudes.

| Intracellular arm / continuation | Final absolute d_G | Final absolute d_N | Late retained split? |
| --- | ---: | ---: | --- |
| Published / bias maintained | 0.899315 | 0.951726 | Yes |
| Published / bias withdrawn | 0.890306 | 0.946773 | Yes |
| No self-activation / bias maintained | 2.30e-6 | 2.01e-6 | Not eligible at start |
| No self-activation / bias withdrawn | Numerically zero | Numerically zero | Not eligible at start |

The full circuit starts with absolute differences 0.899357 for G and 0.951747
for N. After withdrawal it retains **98.99% of the G difference and 99.48% of
the N difference**, with the original orientations. Both genes exceed the
1e-3 contrast threshold throughout the final 20 units in all numerical variants
and both label orientations. The maintained control retains 99.995% and
99.998%, respectively. Withdrawal therefore causes a small relaxation, not
erasure of the established chemical difference.

The self-activation ablation's starting contrasts are already below the
eligibility threshold. Its residual unequal-sensing response remains tiny and
fades to numerical equality after withdrawal. This is a negative contrast
reference, not evidence that removing self-activation erased an otherwise
matched established memory. Such a causal memory-erasure comparison would
require the same established preparation; it was not performed here.

![Chemical contrast after maintained or withdrawn sensing bias](images/endogenous-withdrawal.png)

The main panels show the maximum absolute normalized G/N difference on a
symmetric-log scale that preserves zero. Shading marks the final 20 units;
the dashed line is the per-gene reference threshold. Retention requires both
genes above it with the original opposite orientations. The inset shows the
smaller of the two per-gene retention ratios in the full circuit, making the
small withdrawal response visible. The two intracellular arms start from their
own previously formed states; their preparations are not interchangeable.

### A stable split exists under the same equations as a stable uniform state

After withdrawal, all full-circuit continuations lead near a verified split
equilibrium at gamma=0. Its G/N values, in the plus preparation's orientation,
are approximately (0.0044505, 1.8426723) in cell 1 and (1.9649035, 0.0854615)
in cell 2. The shared ligand is F=0.06586332, and the full physical Jacobian's
largest eigenvalue real part is -0.08644. Exchanging the cells gives the
mirrored split. The budget coordinates are excluded from this spectrum.

The earlier equal-sensing formation test found a uniform equilibrium at the
same intracellular and ligand parameters, with F=0.05854575 and spectral
abscissa -0.08948. The independent reader re-evaluates that saved root under
the identical unforced equations. Together these establish **coexisting locally
stable uniform and split states** in the coupled pair. They do not enumerate
all attractors or their basins. Ligand levels differ between those states
because secretion is endogenous, not because different external ligand values
were imposed.

This reconciles the two formation outcomes: the tested tiny receptor seed
fades, yet a large cue-established difference survives cue removal. Initial
condition and preparation matter. A uniform state's linear stability does
not rule out a separate stable finite-amplitude split. The result clarifies
the capacity of the published circuit comparator; it does not validate the
older production regulator or repair its stationary marker-order constraint.

### Stationarity, numerical agreement and limits

**Eight of 32 finite-time endpoints pass strict stationarity**: the full
circuit's maintained-bias continuations. All 32 nearby polished roots
separately pass residual, proximity and local stability checks. Withdrawn
full-circuit endpoints remain outside the declared strict stationarity limits,
although the maximum root correction across the entire study is only 1.54e-7
of coordinate bounds. A polished root does not change that finite-time label.

Maximum four-variant path discrepancy is 1.85e-10 in normalized coordinates
and 6.33e-8 in eligible positive log coordinates. Root discrepancy is 3.89e-16.
Physical cell-exchange discrepancy is 3.38e-12, cumulative-budget exchange
discrepancy 4.58e-13, global ligand-budget error 4.13e-15 and follow-up segment
budget error 2.74e-14. The reader independently verifies 12,832 saved
observations and 17,710 accepted internal states, including exact source-state
continuity, the restricted derivative jump, source equations and Jacobians.
Sixty-nine focused tests pass, retaining the preceding assay behavior.

The bounded conclusion is **cue-induced selection followed by post-cue
persistence in an endogenously communicating pair**. The cells still exchange
information through the shared ligand pool. No isolation assay, biological
commitment, division, inheritance, spatial sorting or developmental shape has
been established. This chemical comparator has no calibrated experimental
observation map and makes no new unfitted embryonic prediction.

Close the registered comparison without extending the duration, changing
parameters or adding perturbation amplitudes. Production developmental
kinetics, mechanics and GPU code remain unchanged.

Artifacts are under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/endogenous-withdrawal-v1/`.
The `analysis/` directory contains the pinned protocol, compact paths, summary,
independent review and figure; `source/` preserves the pre-outcome design,
implementation, tests and independent reader. Parent source files and the
published PDF are reused by exact hash rather than duplicated. Compact paths
occupy 2.06 MB. Summary SHA-256:
`d8343edfd416b81b30d6555abbb84fe06f5a79cd93f023b522fcb5dfda660f8a`.

```bash
python -m embryo.frozen_assays prepare --config docs/endogenous_withdrawal_config.json \
  --root /tmp/endogenous-withdrawal-recheck
python -m embryo.frozen_assays run --root /tmp/endogenous-withdrawal-recheck
```
