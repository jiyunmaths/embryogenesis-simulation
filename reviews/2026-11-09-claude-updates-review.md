# Review of the updates since my last review (8 Nov 17:37 to 9 Nov 17:17)

Claude (Sonnet 5.5), 2026-11-09, about 18:00–18:30 EST. Exploratory and
unregistered. It adds no claim and no gate.

**Scope.** Everything that changed in the repository after my last review of the
Saiz stage-response work: the continuation of that benchmark (17 further
registered analyses), the regulatory-circuit comparator line, and the mechanics
and contact line (the largest block of work). By my count of new protocol and
assessment documents that is about 40 registered analyses in two working
stretches (17:39–23:38 on 8 November and 07:15–17:17 on 9 November). The
notebook grew from 3,058 to 4,110 lines. There were 12 commits, all on 9
November between 07:44 and 11:33.

**What I used.** [docs/current_state.md](../docs/current_state.md) (new), the
notebook entries from line 3068, the benchmark assessments for the joint-marker,
transient and division studies, the regulatory-constraint assessment, the
published-circuit documents, and [docs/mechanics_integration.md](../docs/mechanics_integration.md).
I also ran my own checks on the calibration export and on the circuit algebra
(below), and ran 9 of the new test files (171 tests pass at low priority in 17
seconds). I did not rerun any registered study, and I did not open any held-out
late or reserved reporter outcome.

## Verdict

The last 24 hours contain one real scientific finding, one good decision, and
one pattern I would stop.

**The finding.** For the project's N/G circuit, stationary cells lie on a single
curve G*(N) whatever their local signal, so the circuit cannot hold a stationary
cell that is high in both markers. I checked the algebra and it is exact (below).
This is a clean structural statement about why the identity outcome is not reached.

**The decision.** The project stopped extending the Saiz early set when it ran
out (four litters, no forecast-time ICM labels), wrote down the dependency
rather than inventing a substitute, and began a comparator with a published
circuit that does support coexpression. The new [work rule](../docs/current_state.md)
("one question, one bounded analysis, one report") is the right instinct.

**The pattern.** The rank test that exposed the structural rigidity is
mis-specified, and it was then used as a fitting target. And the mechanics
chain has kept the earlier shape (six registered steps on one engineered
four-cell preparation, with two more proposed) in the same hours the work rule
was written.

## What changed

| Thread | Registered steps | Net result |
| --- | ---: | --- |
| Saiz early benchmark | 17 (8 Nov evening) | Early-litter fits fail on fraction and rank; label reconstruction passes; no late data opened; blocked on forecast-time ICM annotations |
| Live reporter data (Kim-Yip) | included above | Reader works; 201 divisions measured; constant forecast beats linear; adjustment fails; synthetic identifiability only |
| Regulatory constraint and comparator | 5 (9 Nov morning) | Algebraic ordering constraint; De Mot circuit: stable coexpression, split persists after cue withdrawal, removing self-activation erases it |
| Contact and mechanics | about 18 | Contact estimators, curved-interface mesh, reduced event model, doublet and four-cell mechanics, confined bidirectional coupling; free four-cell recovery still unqualified |

Saiz benchmark outcomes in order:

- **Endpoint label audit:** passes. Balanced accuracy is 98.81% in controls and
  96.59% in treated embryos, with maximum litter error 4.30 points. This
  answers my earlier worry about the endpoint rule: labels can be reconstructed,
  but absolute concentration cuts stay unidentified.
- **Joint-marker ordering:** model rho is −1 and the data are −0.39 to −0.73;
  all seven evaluable comparisons exceed the 0.20 budget.
- **Transient feasibility:** none of 119,070 full-data candidates satisfies
  every constraint. Omitted-litter effect error improves to 11.62 points
  against 13.78 for the duration baseline, but all four joint gates fail.
- **Slower G (tau_G 0.1 to 1):** worsens every fraction error (mean arm error
  6.36 to 43.57 points).
- **Constraint audit:** tau_G and tau_F = 0.1 are the project's own assumptions,
  not published values (a documentation correction worth having). The fitted
  clock implies N half-times near 80 hours.
- **Division forecasts on live reporters:** constant continuation beats linear
  extrapolation (7.29% against 18.26%); a shared postdivision adjustment fails
  (7.293% to 7.254%).
- **Eligibility:** the lineage flag uses terminal membership, so ICM-specific
  forecasting needs outside annotations. A blank 201-mother worklist and a
  draft data request exist; nothing has been sent.

## Alignment with the objectives

| Outcome or aim | Contribution in this period | Alignment |
| --- | --- | --- |
| Chemical organization (reached, conditionally) | Published-circuit tests add a maintenance result (self-activation terms carry the split) | Moderate; two-cell chemistry, not the Gierer–Meinhardt line |
| Cell identity (not reached) | Structural reason found; comparator started; no discriminating observable chosen yet | **Good diagnosis, no test yet** |
| Shape symmetry breaking (not reached) | Numerical mechanics for bonded doublets and a confined four-cell preparation | Weak; every shape setup is externally loaded or engineered |
| The coupling (chemistry changes mechanics changes chemistry) | First integrated run (confined four-cell): only moving versus fixed contacts exceeds the 0.01 floor (0.0219 formation, 0.0188 maintenance); tension, adhesion and polarity effects are below it; formation does not produce opposing profiles | **Answers the question, and the answer is "small"** |
| An experimental prediction excluded from fitting | Early set exhausted; late set closed; ICM-specific test blocked on external data | Stalled by a dependency, not a decision |

## Follow-through on my previous recommendations

| My 8 Nov 17:37 recommendation | What happened |
| --- | --- |
| Keep late set closed; assess the endpoint rule with a stop rule | Closed and assessed (passes). Stop rule not applied: six further analyses followed on the same four litters before the data ran out |
| Separate dynamics from measurement (control arm carries the rule) | Done as suggested; it works, so measurement is not the obstacle for binary labels |
| Per-arm constant baselines and a noise floor | Not done; noise acknowledged but not quantified (see concern 1) |
| Hold the junction line | Done. The junction line closed and has not resumed |
| Reconnect to the thesis; integrated model | Started: confined four-cell chemistry plus mechanics, with spatial ligand |
| Commit and tag | Partly done: 12 commits. See concern 6 |

## What I checked myself

All on the project's own prepared calibration export, no held-out data.

1. **The N/G curve is exact.** Starting from random signals (0.18 to 26.5) and
   three initial states each, 99 equilibria of the full-precision ODE sit within
   1.2e-10 (relative) of G*(N) = K(α/N−1)^{1/4}/√(1+N²), and G* is strictly
   decreasing on (0, α). The project's algebra is correct.
2. **I reproduce the experimental correlations.** My per-embryo Spearman means
   on the 941 endpoint ICM rows match all eight litter/arm values in the
   assessment (−0.629, −0.728, −0.604, −0.393, −0.683, −0.630, −0.680, −0.500).
3. **Those correlations come from class structure, not within-class order.**
   Control within-class means are EPI-only −0.11, +0.31, 0.00, +0.48 and PRE-only
   +0.30, −0.01, +0.29, −0.02. The negative all-ICM value arises because two
   classes sit in opposite corners.
4. **A noiseless two-class embryo already gives the observed value.** Two
   perfectly separated classes with unordered cells inside each class give an
   expected Spearman of −0.75 at 50:50 (n = 10 to 30), −0.63 at 30:70 and
   −0.27 at 10:90. The control litters (−0.60 to −0.68) are in that range.
5. **Class composition changes sharply.** ICM cells in untreated starting
   littermates (n=190): EPI 13.2%, PRE 23.2%, DP 62.1%, DN 1.6%. Control
   endpoints (n=364): 43.1%, 47.5%, 8.5%, 0.8%. PD03_1 endpoints (n=577):
   78.0%, 13.5%, 4.5%, 4.0%. The authors classified starting and cultured cells
   on different scales (the project's own note), so treat the DP drop as
   indicative.

## Concerns

1. **The rank test is mis-specified, and then it was used as a fitting target.**
   A rank correlation over all ICM cells measures how cleanly two classes
   separate, not what the circuit's curve says (that cells within a class are
   strictly ordered). Points 3 and 4 above show that a perfectly rigid model with
   realistic noise would not give −1; it gives about −0.6 to −0.75. The project
   notes that noise is uncalibrated, but the next study (transient feasibility)
   treated rank as a calibration constraint and the search landed on earlier
   transients, which lower |rho| by staying off the curve. That is fitting
   noise-attenuated cluster structure with a clock. The strict-ordering
   statement is still true and useful; it should be tested within classes and
   against a noise baseline, not through the all-ICM statistic.
2. **The data's dominant feature is not a target yet.** About 62% of starting
   ICM cells are double-positive and about 8% are by the end of control culture
   (point 5). The EPI-fraction target addresses a 13% minority at the start.
   The published-circuit comparator supports stable coexpression, which is the
   opposite of what control culture does. The comparator has not been tied to any
   data observable, and [docs/current_state.md](../docs/current_state.md) says to
   declare one first. DP resolution is the obvious candidate.
3. **The mechanics chain contradicts the new work rule.** The free four-cell line
   has six registered steps (qualification, junction maintenance, interface
   extension, full run, clock pilot, full clock refinement) and proposes two
   more. Of the five failures it retains, two look like hygiene: the accepted-
   interval sum misses its gate by 1.28e-10 against 1e-10 through native-addition
   rounding, and 35 collision flags are all exact shared-vertex contacts. The
   proposed next step ("repair and qualify clock accounting and collision
   predicates") targets those two. This is the same shape as the stationarity
   gate I flagged on 8 November. The three physical failures (raw rim force,
   late speed in finer meshes, fitted-angle trend) matter more.
4. **The integrated answer is not stated plainly.** After many hours of
   mechanics engineering the coupling result is that tension, adhesion and
   polarity feedback are below the 0.01 floor and only contact movement exceeds
   it. This is consistent with the earlier conclusion that the loop is nearly
   inert. It is a result, and it sits in the middle of a 14 KB "short" entry
   point.
5. **The stalled prediction needs an action from you.** The held-out benchmark is
   blocked on forecast-time ICM labels and the request email is a draft. That is
   the decision most likely to move the project's validation goal.
6. **Provenance and length.** The 12 commits are a real improvement, but 52 of
   288 `embryo/` modules and 83 of 310 test files are untracked, including all
   of the free four-cell code written after 11:33 (`vertex_mesh`, `vertex_complex`,
   `contact_coupling`). One tracked file, `embryo/regulatory_context.py`, imports
   two untracked modules (`proliferation_gpu`, `proliferation_memory_gpu`) inside
   a function, so a fresh clone fails on that path. `docs/current_state.md` has a
   single paragraph of about 6.5 KB, and the README carries a single paragraph
   with about 25 benchmark links.

## Recommendations

1. Replace the all-ICM Spearman statistic with within-class correlation plus
   class composition, give any rank statistic a noise baseline (my toy
   gives the scale), and drop the rank constraint from the transient search
   until that exists.
2. Name the discriminating observable now: the DP fraction (about 62% to 8.5%
   in control, 4.5% with MEK inhibition) next to the EPI fraction. Run the
   frozen scorecard once on the De Mot circuit with clock only, and once on the
   current circuit, as one registered comparison with a stop rule.
3. Apply the work rule to mechanics: one more step, then decide whether the aim
   is free four-cell qualification or an integrated-model result. Re-aim the two
   hygiene gates (tolerance scaled by step count; shared-vertex predicates) and
   make the consequence gate "does free mechanics move the chemistry by more
   than 0.01?"
4. State the coupling result in the README in one sentence (moving contacts
   0.02; tension, adhesion and polarity below 0.01) and cut `current_state.md`
   to one page.
5. Send the ICM data request, or decide to use all-lineage events, so the
   held-out test has a path.
6. Commit the remaining code and tests, move the legacy `proliferation_*` import
   into a tracked module, and tag.

## Limits

- I read the notebook and selected assessments; I did not audit the mechanics
  numerical claims beyond running a sample of tests.
- My checks use calibration data only. The toy in point 4 is a toy: it ignores
  within-class structure that the data may carry, and the classes come from the
  authors' clustering on the same two channels.
- The count of "about 40 analyses" is from document inventory and is approximate.
- Other sessions edit this repository while I review; files changed after about
  18:10 are not reflected. The memory index listed an "evening updates" note that
  did not exist; I replaced it with this one.

## Reproducibility

Scratch scripts are in my scratchpad, not the repository: `curve.py` (equilibria
and rank toy), `rho.py` (per-embryo and within-class Spearman), `classes.py`
(class composition), `imports.py` (tracked-versus-untracked import check). All
read the prepared export at
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/prepared/calibration_cells.json`.
The test sample was

```
nice -n 19 python -m pytest -q tests/test_regulatory_constraint.py tests/test_tristable.py \
  tests/test_joint_marker.py tests/test_endpoint_observation.py tests/test_transient_feasibility.py \
  tests/test_synthetic_identifiability.py tests/test_contact_reconstruction.py \
  tests/test_contact_dynamics.py tests/test_cap_doublet.py
```
