# Identity milestone: a measurable response before a circuit fit

**Question:** does MEK inhibition shift the ICM marker population toward higher
NANOG and lower GATA6, and what assumptions would make that measurement
comparable with our two regulatory circuits?

This is a deliberately limited prerequisite for identity modeling. It is not a
test of commitment or a declaration that a high marker level is a cell type.
The biological motivation is signal-dependent regulation of the EPI/PrE choice,
not the failure of our previous threshold or correlation scores. The author
study explicitly tests timed FGF–ERK modulation:
[Saiz et al., 2016](https://doi.org/10.1038/ncomms13463).
This endpoint readout cannot measure a same-cell transition or DP-resolution
rate. The previously failed or blocked comparisons remain unchanged.

## One observable, with two components

For each marker, compare a random cell from a random treated embryo with a
random cell from a random control embryo **in the same litter**. Give each
embryo equal weight, each cell within an embryo equal weight, and each of the
four litters equal weight. The two components are

$$
U_N=\Pr(Y_N^{\rm treated}>Y_N^{\rm control})+
\tfrac12\Pr(Y_N^{\rm treated}=Y_N^{\rm control}),
$$

$$
U_G=\Pr(Y_G^{\rm treated}<Y_G^{\rm control})+
\tfrac12\Pr(Y_G^{\rm treated}=Y_G^{\rm control}).
$$

Both components equal 0.5 for identical distributions. Values above 0.5 indicate
the hypothesized marker bias; they are probabilities of superiority, **not
fractions of cells that switched identity**. Retain both components rather
than letting a favorable NANOG shift conceal an unfavorable GATA6 shift.
No EPI/PRE/DP/DN classification or concentration threshold enters this score.
The existing manually derived ICM membership remains part of sample selection.

Only the already prepared early calibration export is read: 26 endpoint
embryos from four litters, Control and PD03_1 arms. Starting samples, late Saiz
outcomes and reserved reporters are not scored. These data have already been
examined adaptively; the result is exploratory, not prospective validation.
Report all four litter values, their equal mean, the litter range and four
leave-one-litter-out means. Do not treat the many cell pairs as independent
replicates or label these descriptive ranges confidence intervals.

## Observation model and identifiable part

For litter l, embryo e, cell c and marker m, write

$$
Y_{lecm}=f_{lm}(X_{lecm})+\delta_{lem}+\epsilon_{lecm}.
$$

X is the model's latent marker activity; Y is measured processed fluorescence.
The increasing function f represents an unknown monotone activity-to-readout
conversion shared across the two arms within a litter. Delta is a residual
embryo/arm offset and epsilon is measurement variation. The functions may
differ between markers, litters and circuits. **If delta and epsilon vanish,
the ordinal observable does not depend on the particular increasing f.**
This identifies a useful readout on an ordinal scale without inventing absolute
concentration units. It does not identify delta, epsilon, initial activities,
the drug's effective inhibition or the physical clock.

The author's pinned [empirical-Bayes correction](https://github.com/nestorsaiz/saiz-et-al_2016/blob/7d97303703c40fa754c37990fab3049690e57cff/empirical_bayes.R)
computes `log(raw + 0.0001) - embryo_depth_slope * Z`. It does not center every
embryo, but its depth slopes depend on embryo measurements and pooled
regime/panel estimates. The published processed table is not newly corrected
on a training-only split. We neither reopen source outcomes nor re-estimate
that correction; this is another reason not to claim pristine held-out
validation. Corrected-versus-raw agreement is a sensitivity check, not proof
that measurement error or residual batch effects are absent.

As a transparent sensitivity, report the exact weighted half-mass interval of
the oriented differences `treated N - control N` and `control G - treated G`
on the corrected-log scale. A common adverse additive shift of that size
can change the direction of the superiority statistic. This is a robustness
margin in processed units, **not** an estimated technical-noise amplitude.
An unknown embryo-specific transformation can invalidate the common-map
assumption even when both circuits have the correct underlying biology.

## Bounded comparison and stopping condition

The [protocol](identity_observation_protocol.json) fixes a maximum of sixteen
integrations for a later eligible comparison: two circuit packages, two
matched arms, BDF/Radau at two tolerances. Existing source kinetics stay fixed;
ligand secretion, accumulation and loss remain dynamic. A common experimental
intervention must be translated into each model's signaling equations. Their
different internal architectures and ligand kinetics mean this would compare
complete model packages, not isolate self-activation alone.

Before those integrations, provide four justified inputs:

1. A shared arm-independent readout/error law, or independently constrained
   bounds that leave the prediction distinguishable despite that uncertainty.
2. An initial-state ensemble linked to the experimental preparation, including
   receptor/ERK/ligand where required. Starting and endpoint scales differ;
   copying raw values between them is not justified.
3. A physical time conversion independent of the scored treatment outcomes.
4. A justified mapping from PD03_1 to residual ERK activation/signaling in both
   models. Setting an arbitrary residual fraction is not drug calibration.

Missing inputs stop the comparison before simulations or scoring. Using each
model's unrelated native start, declaring 100 model units to be culture hours,
or adding a fitted noise term would manufacture interpretability. A conditional
ideal-blockade toy could be a separate question, but is not this comparison.

If all inputs become available, freeze the concrete state ensembles, clock,
intervention, numerical limits and output map in a new executable registration.
Assess both components and each litter, retaining disagreement; matching this
one intervention would still not establish biological identity. Growing graphs
and division follow an interpretable comparison, not just successful ODE solves.

## Reproduction

`benchmarks/stage_response/identity_observation.py` uses only the Python standard
library. It pins this design, the calibration export, author preprocessing
sources and candidate circuit sources before scoring. It never imports a
circuit solver. Manufactured tests cover equal embryo weighting, ties,
increasing-map invariance, offset counterexamples, duplicates and closed-split
guards. The independent saved-data audit reimplements scoring separately.

```bash
python -m pytest -q tests/test_identity_observation.py
python benchmarks/stage_response/identity_observation.py \
  --output /tmp/identity-ordinal-observation --execute
```

An output folder is created once and never overwritten. See the separate
[assessment](identity_observation_assessment.md) for outcomes and the decision.
