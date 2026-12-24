# Review of the evening updates of 11 November

Claude (Fable 5.2), 2026-11-11, about 20:50–21:10 EST. Exploratory and
unregistered. It adds no claim and no gate.

**Scope.** The work of 11 November from 18:19 to 20:49, after
[my earlier review of the day](2026-11-11-claude-todays-updates-review.md): the
closing of the imposed-split maintenance series, the registered
random-heterogeneity formation matrix, its single-condition numerical
refinement, and the cell-number comparison at 8, 16 and 32 cells.

**What I used.** The five new notebook entries, the three formation methods and
assessments, the closing target/background assessment,
[docs/current_state.md](../docs/current_state.md), `embryo/formation_assay.py`,
and the saved per-cell exports on data4. I ran my own short integrations with
the project's model classes (74 seconds of CPU at low priority) and the four new
test files (29 tests pass). I did not rerun any registered study or open any
held-out outcome.

## Verdict

**The response to the last review was the right one, and it was done well.** The
maintenance chain was closed without new integrations. The formation question
was registered before its outcomes, with saved draws, paired transports, two
solvers, a preserved failure and an independent audit. The result confirms the
forecast: with a 3% random cue the shared pool forms in 12 of 12 draws, with
18.75% N-dominant cells and the rest coactive. The assessments are careful not
to call this a regulated proportion.

**One finding is missing from the assessments, and it changes the next step.**
In the shared pool the outcome is a copy of the cue passed through a fixed
single-cell threshold. Writing a cell's *gain* for its reception multiplier
during the cue, a cell becomes N-dominant when its gain is more than about 2.5%
below the population mean. That rule gives the exact N-dominant count in 101 of
the 120 registered shared-pool preparations. The population is therefore not choosing
a proportion. The near-constant 17–20% across 8, 16 and 32 cells is the fraction
of a Gaussian cue that lies beyond the threshold.

Two consequences follow. The removal and recovery test recommended at 20:49 is
nearly decided in advance under the withdrawn-cue design, and the 2.5% threshold
itself depends on the cue coinciding with the initial rise from zero.

## What changed

| Time | Study | New integrations, compute | Outcome |
| --- | --- | --- | --- |
| 18:19–18:34 | Target/background cross, finalized from saved outputs | none | Late profile follows the target's starting state; series closed |
| 18:30–18:57 | Random-heterogeneity formation, 16 cells, six amplitudes | 292 trajectories, 1,202 s | Shared pool forms in 10 of 12 draws at 2% and all 12 from 2.5%; local ring needs about 5%; one path gate fails |
| 20:17–20:21 | Refinement of the one failing condition | 2 trajectories, 43 s | Composed matrix passes all 4,388 gates; no classification changes |
| 20:25–20:49 | Cell number 8, 16, 32 at 3% and 10% | 200 trajectories, 1,020 s | Transport difference holds; shared N-dominant 16.67%, 18.75%, 19.79% at 3% |

Three studies in about two and a half hours, each ending with a recommendation
that was not launched. That is a marked change from the afternoon.

## Follow-through on the earlier recommendations

| Recommendation | Status |
| --- | --- |
| Register the random-heterogeneity experiment | **Done**, and extended to three cell numbers |
| State the cue threshold beside 3%-cue results | Partly. It is in the closing assessment, but not in items 5 to 11 of `current_state.md` |
| Stop the maintenance chain | **Done** at 18:34 |
| Ask what sends the coactive majority to G-dominant | Not done as a study. Checks 3 and 6 below give an exploratory answer |
| Commit and tag | Not done |

## What I checked myself

Checks 1 to 5 read the saved registered exports only. Checks 6 to 8 are my own
integrations with `VectorReception`, the registered draws and parameters, BDF at
rtol 1e-10, shared pool, three seeds (11001–11003).

1. **The reported numbers reproduce.** The band fractions in all 20 conditions
   follow from the per-cell exports, and the number of preparations containing
   a non-coactive cell equals the reported formation count in each. My rerun of
   seed 11001 at 3% matches the saved endpoint to 3.8e-11.
2. **N-dominant cells are the low-gain cells.** In all 106 shared-pool
   preparations that contain N-dominant cells, those cells are exactly the
   lowest-gain cells. The single rule "gain below −2.5%" gives the exact count
   in 101 of 120 preparations and misclassifies 25 of 2,112 cells. At 5% and
   below it misclassifies 7 of 1,440 cells, all within 0.17 points of the
   threshold. At 3% it predicts 16.67%, 18.75% and 20.05% for 8, 16 and 32
   cells, against the registered 16.67%, 18.75% and 19.79%.
3. **G-dominant cells follow two simple conditions.** In the 13 shared
   preparations that contain them, a cell is G-dominant either because its own
   gain is above about +18.7%, or because N-dominant cells are at least half
   the pool, in which case every other cell is G-dominant (the 4:4 and 9:7
   draws).
4. **The rule weakens only at the strongest cue.** At 10% it over-predicts at 8
   and 16 cells (36.5% against 32.3%, and 39.1% against 33.9%) and is close at
   32 cells (39.6% against 38.5%). Where it fails, marginal cells stay coactive
   or turn G-dominant in draws with many N-dominant cells. This is the only
   sign of collective limitation, and it is modest.
5. **The local ring behaves the same way with a higher threshold.** Own gain
   below about −6.2% classifies 98.2% of 2,112 cells. Comparing each cell with
   its two ring neighbours (own gain minus a quarter of their mean) raises this
   to 99.2%. So the rise in local formation
   with cell number (1, 2 and 6 of 12) is what a fixed threshold predicts: more
   cells give more chance of one cell beyond about two standard deviations.
6. **Removal after cue withdrawal gives no recovery.** Starting from the
   time-100 endpoints (5, 4 and 3 N-dominant cells) and continuing to 300:

   | Intervention | Result in all three seeds |
   | --- | --- |
   | Remove every N-dominant cell | The rest relax to the uniform state (N 1.501, G 0.960); none becomes N-dominant |
   | Remove the same number of coactive cells | N-dominant cells unchanged; the rest shift toward G but stay coactive |
   | Keep the N-dominant cells and an equal number of coactive cells | Every coactive cell becomes G-dominant (N 0.085, G 1.965) |

   The coactive cells differ by at most 1.6e-4 in N at the time of removal, so
   they cannot take different fates afterwards. Cells stayed coactive with the
   shared ligand 11% above its uniform level (0.0652 against 0.0585), so the
   flip to G-dominant needs more than that. Three to five N-dominant cells of
   16 raise it by only 3% to 6%.
7. **With the heterogeneity kept on, recovery is partial.** Keeping the 3%
   gains for the whole run gives 6, 4 and 4 N-dominant cells. After removing
   them, 3, 0 and 1 of the remaining cells become N-dominant. The converts are
   the lowest-gain cells left, roughly those more than 2% to 2.6% below the new
   population mean.
8. **The pulse threshold depends on timing.** The same 3% draws applied for ten
   time units after the uniform state has settled (time 100 to 110) leave no
   contrast in any of the three seeds. At 10% the settled state gives 5, 4 and
   3 N-dominant cells against 6, 4 and 5 at the start. The implied pulse
   threshold on the settled state is about 7% to 8% (bracketed by one seed),
   against 2.5% at the start. Kept
   on from time 100, the 3% gains give 3 N-dominant cells in each seed.

## Concerns

1. **The mixture is set by the input distribution.** Which cells switch, and how
   many, is read off the cue (check 2). The assessments rightly decline to call
   18.75% a set point, but they leave the cause open ("does not identify which
   component causes the increase"). The saved data identify it, with no new
   integration. This is amplification of imposed differences into discrete
   states, which is a real result. It is not yet a population that regulates
   its own composition.
2. **The removal test is nearly decided in advance.** With the cue withdrawn,
   the coactive cells are identical and deterministic, so removing the
   N-dominant cells must leave a uniform population (check 6). A registered
   study would spend a protocol and about twenty minutes to confirm a symmetry
   argument. The informative version keeps the heterogeneity on (check 7).
3. **The 2.5% figure is tied to the start of the run.** The cue window of 0 to
   10 coincides with expression rising from zero, when cells pass close to the
   boundary between the coactive and N-dominant states. A settled population is
   about three times less sensitive to the same pulse (check 8). Cue timing is
   a hidden factor in the registered design.
4. **The model still does not make a G-dominant population from weak cues.**
   Coactive cells turn G-dominant only when N-dominant cells are about half the
   pool, or when their own gain is very high. This sharpens the comparison I
   raised earlier with double-positive cells falling to about 9% in control
   culture. It still needs the observation map before it is formal.
5. **A second correction study in one day, for a predictable cause.** The
   failing path gate was at cell 5 of seed 11005 at 2.5%, whose gain is −2.37%.
   That is the least-shifted cell that still became N-dominant anywhere in the
   shared-pool matrix at 5% and below, and the solver discrepancy peaks at time
   39, during its late transition. A cell near the threshold switches slowly and amplifies solver error. The
   gate will fail again whenever a draw puts a cell there, and that can be seen
   from the gains before integrating.
6. **Provenance.** There are still no commits since 9 November 11:33. The tree
   now has 748 untracked entries, 172 of them under `embryo/` and `tests/`,
   including every module behind today's results.

## Recommendations

1. Add a per-cell analysis of outcome against gain to the formation assessment.
   It uses saved data only and replaces the open question about cell number
   with an answer.
2. Redesign the removal test before registering it. Make persistent
   heterogeneity the main arm, keep the withdrawn-cue arm as a symmetry control
   with its prediction written down, and report how many removed N-dominant
   cells are replaced. My counts (3 of 6, 0 of 4, 1 of 4) are a forecast.
3. Declare cue timing and duration as factors, or adopt standing heterogeneity
   as the default cue.
4. Flag near-threshold draws before integration (within about 0.2 points of
   2.5%) and choose their tolerance in the protocol, so that the path gate does
   not need a correction study.
5. Commit and tag.

Further out, a deterministic model with a fixed cue can only return a function
of that cue. Proportion regulation needs either ongoing noise or coupling
strong enough to move the threshold. One bounded sensitivity question would
test the second: how much must ligand production by N-dominant cells rise
before the N-dominant count stops tracking the cue?

## Correction to my earlier review

I described the random-heterogeneity experiment as "the identity
symmetry-breaking experiment, including proportion regulation", and reported a
"roughly size-invariant" N-high fraction as if it were evidence of regulation.
The registered data show that the invariance is a property of the cue
distribution. Your assessments were more careful than my wording.

## Limits

- Checks 6 to 8 use three seeds, the shared pool only, one solver, and a horizon
  of 300. They are forecasts.
- The threshold rule is fitted to the same data it describes. Its accuracy at
  10% is lower, and I did not test other cue distributions.
- "Gain kept on" changes the model's reception permanently; whether that is a
  better description of an embryo than a pulse is a modelling choice I have not
  checked against data.
- I read the three formation assessments in full and the refinement and audit
  code only in outline. I did not audit the 4,524 numerical gates.
- No files changed after 20:49 while I wrote this.

## Reproducibility

Scratch scripts are in my scratchpad, not the repository: `gain.py` and
`rule.py` (threshold analysis of the saved exports) and `recover.py` (removal,
persistent heterogeneity and cue timing). They read
`random-heterogeneity-formation-v1/per_cell_endpoints.csv` and
`formation-cell-number-v1/cell_profiles.csv` on data4 and
`docs/random_formation_protocol.json`. The test run was

```
nice -n 19 python -m pytest -q tests/test_formation_assay.py tests/test_formation_refinement.py \
  tests/test_formation_size.py tests/test_target_background_cross.py
```
