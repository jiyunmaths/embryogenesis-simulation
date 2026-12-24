# FGF4 from the ICM at the normal total: protocol (fgf4-source-location-v1)

Registered before any outcome. Runner: `benchmarks/fgf4_source_location.py`. Verifier (written before outcomes):
`reviews/2026-12-12-claude-fgf4-source-location-verify.py`. Tests: `tests/test_fgf4_source_location_study.py`.

## Question

When FGF4 comes only from ICM-class cells, in the same total amount as when every cell secretes, does the
NANOG/GATA6 (EPI/PrE) decision change?

**Why now.**
- In trophectoderm-layer-v2, FGF4 from the ICM alone (secretion × R(u)) gave no GATA6-high cell on either chassis.
- Spreading the same reduced total over every cell also gave none. That total was about 0.25 of normal on the
  reference chassis and 0.43 on the radial chassis.
- Codex's trophectoderm-matched-secretion-v1 (radial chassis, replayed sources) also found no GATA6-high cell at that
  reduced total.

Both arms sat below the level at which the network makes any PrE, so the location question could not be answered.
This study restores the total and moves only the source.

## The rule

At each network step, every cell's FGF4 secretion is multiplied by

    factor_i = R(u_i) × S / S_icm,   S = Σ_j s_j N_j,   S_icm = Σ_j s_j N_j R(u_j)

- s is the secretion capacity.
- N is the NANOG concentration at the start of the step.
- u is the TE programme of the trophectoderm-layer switch (unchanged from v1/v2).
- R(u) = 1/(1 + (u/0.2)²).

**Effects of the rule.**
- At the start of every step, the total secretion equals what every cell would secrete in the same state.
- The share of each cell follows R(u). A TE cell (u ≈ 0.8) keeps about 6% of its weight.
- Before compaction u = 0, so the factor is exactly 1. The runner sets it to exactly 1 whenever every weight is 1, so
  no rounding difference enters before the switch acts.

**What stays unchanged:** uptake, receptors, contact transport, the cavity compartment, the commitment memory and every
other rule.

**Matching limit.** Matching is state-wise, at the step start. Within a step the factor is held, so the totals can
drift a little; the drift is measured (below).

## Arms

Each arm runs the five histories 1311–1315, giving 25 runs in all.

| arm | chassis | FGF4 secretion |
|---|---|---|
| `ref_all` | frozen reference, early clock (v2 `ref_layer`) | unchanged: every cell |
| `ref_icmsrc` | the same | × factor (ICM-class source, normal total) |
| `rad_all` | radial divisions, unequal inheritance, embryo sign k 0.725, late clock (v2 `rad_layer`) | unchanged |
| `rad_icmsrc` | the same | × factor |
| `rad_milli` | the same | × (1 + 0.001 (factor − 1)): the same pattern at 1/1000 strength, same total |

**Why the sensitivity arm.** Labels feed back into the mechanics: identity contrast sets contact tensions and pocket
pressure. The coupled model is also known to be perturbation-sensitive in inner/outer status, so any change in
secretion can move a few cells for reasons unrelated to where FGF4 comes from. `rad_milli` makes the same
location-shaped change, 1000 times weaker, and gives the floor against which label differences are judged.

**Model.** 64 cells, step 0.125 to t = 34.5, GPU energy gradient (declared). No model file is edited.

**Couplings on:**
- moving cells;
- cavity as a pocket body with the shell envelope;
- cavity ligand compartment;
- the reference commitment memory;
- the TE/ICM switch. It is a read-out in the `_all` arms and sets the source in the `_icmsrc` and `rad_milli` arms.

## Records added to v2's

**Every step:**
- the scale S/S_icm: applied in the `_icmsrc` arms (at 1/1000 strength in `rad_milli`), counterfactual in the `_all`
  arms;
- the ICM share S_icm/S;
- the totals at the step start and end, and the end-of-step mismatch (actual/all-cell total − 1);
- the mean sensed FGF4 level of ICM-class, TE-class, unresolved, inner and outer cells, with the coefficient of
  variation across cells.

  The sensed level is what a cell senses: its own site, plus its cavity share once a cavity lines it. It excludes the
  memory offset.

**At the marks**, per cell:
- NANOG, GATA6 and own-site FGF4 concentrations, and the sensed level;
- the applied factor;
- its contact conductance in total, to TE-class cells and to ICM-class cells;
- its local loss coefficient (decay × capacity + uptake).

**Marks:** 32 cells (t = 9.125), 44 (12.125), 64 (18.625), t = 28.125 and the end, 34.5.

**Matching gate.** This is not a forecast. In every `_icmsrc` and `rad_milli` run, the 99th percentile of
|end-of-step mismatch| must be ≤ 0.05. If it is not, the location comparison is reported as provisional.

## Forecasts (scored)

"In ≥4/5" means in at least four of the five histories. Pairs compare the same history across arms.

| item | statement | P |
|---|---|---|
| S1 | All 25 runs finish clean (v2's completeness) and aligned (layer, sensed levels and source records). | 0.85 |
| S2 | The `_all` arms reproduce v2's layer arms exactly: addresses, inner flags and labels at every mark, and u, v within 1e-9, in all ten histories. | 0.90 |
| S3 | PrE returns: `rad_icmsrc` has ≥2 GATA6-high ICM-class cells at 64 cells in ≥4/5. | 0.80 |
| S4 | Location-neutral ICM split: at 64 cells, `rad_icmsrc`'s ICM NANOG-high and GATA6-high counts are each within 2 of `rad_all`'s, in ≥4/5 pairs. | 0.70 |
| S5 | ICM pushed towards PrE: at 64 cells, `rad_icmsrc`'s ICM NANOG share is below `rad_all`'s in ≥4/5 pairs. | 0.25 |
| S6 | The whole-embryo clonal split survives: `rad_icmsrc` has 32 NANOG-high and 32 GATA6-high cells at 64 cells in ≥4/5. | 0.65 |
| S7 | Reference chassis: at 64 cells, `ref_icmsrc`'s whole-embryo NANOG-high and GATA6-high counts are each within 2 of `ref_all`'s, in ≥4/5 pairs. | 0.65 |
| S8 | Local enrichment: at 44 cells, (ICM mean / TE mean of the sensed level) in `rad_icmsrc` divided by the same ratio in `rad_all` is ≥ 1.10, in ≥4/5 pairs. | 0.20 |
| S9 | Near-uniform field: in `rad_all` at 44 cells, the coefficient of variation of the sensed level across cells is < 0.10 in ≥4/5. | 0.65 |
| S10 | Sensitivity floor: at 64 cells, `rad_milli`'s ICM NANOG-high and GATA6-high counts and whole-embryo NANOG-high and GATA6-high counts all equal `rad_all`'s, in ≥4/5 pairs. | 0.60 |

**Reported, not scored.** Per history at 64 cells, the distance D = |ΔICM NANOG-high| + |ΔICM GATA6-high| from
`rad_all` is reported for `rad_icmsrc` and for `rad_milli`. A history's change counts as a location effect only where
D(`rad_icmsrc`) > D(`rad_milli`).

Classes and labels:
- ICM and TE classes come from u and v, as in v2: ICM if v > 0.4 and v > u; TE if u > 0.4 and u > v.
- The labels are the model's NANOG-high and GATA6-high calls.
- The ICM NANOG share is NANOG-high / (NANOG-high + GATA6-high) among ICM-class cells. A pair with no labelled ICM cell
  counts against S5.

### Reasoning behind the forecasts (before any run)

**Exchange beats loss.** The live model's ligand exchange between neighbouring sites is L²·g_ij, with g_ij =
G·area·R0/d. At 64 cells, the faces and spacings give about 0.3–0.5 per cell in total. Local loss is θ·η·V + uptake ≈
0.0034. That is a ratio of about 100, so the screening length is roughly 10 cell spacings, against an embryo about 4–5
cells across.

**So FGF4 should be close to well mixed.**
- Moving the source to the ICM should change what ICM cells sense by only a few per cent (S8 unlikely).
- The control field should vary by under 10% across cells (S9 likely).

**The split is clonal.** In the controls, the whole-embryo split at 64 cells is the clonal 32:32 in 9 of 10 histories,
set by the zygote cue long before the ICM exists. Restoring the total should therefore restore PrE (S3) and leave the
split almost unchanged (S4, S6, S7).

**The sensitivity arm.** A 1/1000 change shifts what cells sense by about 1e-5. The clonal plateau held under every
small change tried so far. Inner/outer status, however, moved in a few cells under step-size changes. Equal counts
in at least four histories is therefore likely but not safe (S10).

**The uncertainty** is how strongly a few per cent of extra signal tips cells still undecided at 32–44 cells. That is the
window in which labels form, and it is the same window in which the switch makes the ICM.

## Interpretation fixed in advance

- **S3 and S4 true.** At the normal total, FGF4 from the ICM acts like FGF4 from every cell. The model's FGF4 is
  effectively a whole-embryo signal. Stage 3 then needs only an ICM secretion rescale: the measured scale, reported
  over the label-forming window, is the multiplier. It does not need a refit of the response.
- **S3 true and S4 false**, or S5 true. Location matters at the normal total. Stage 3 must refit the response, not
  only the dose.
- **S3 false.** Even the full total from the ICM cannot make PrE; location matters strongly.
- **The floor.** A difference in `rad_icmsrc` no larger than `rad_milli`'s is sensitivity of the coupled model, not
  location.
- **S8 and S9** say whether the cause is the transport range. The recorded exchange/loss ratio at the marks gives it
  directly.

## Rules

- The study runs once; a fix needs a new version.
- Failed runs are kept and reported. Post hoc analyses are labelled.
- The build check runs history 1316 at step 0.5 through every arm, the summary and the scorer, and prints no model
  outcome.
- Pinned files include the runner, v1's layer runner, the chassis runners, the model files, this protocol, the
  verifier, the tests and v2's ten layer-arm runs.
