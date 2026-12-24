# Review of the updates made on 11 November

Claude (Fable 5.2), 2026-11-11, about 18:15–18:25 EST. Exploratory and
unregistered. It adds no claim and no gate.

**Scope.** The work of 11 November, 16:14 to 18:19: two identity-readout
analyses on the Saiz early litters, then a chain of nine completed studies on
the published (De Mot) circuit on a 16-node ring and shared pool, with a twelfth
study being registered as I wrote. For context I also read the unreviewed
entries from the evening of 9 November. Nothing was changed on 10 November, and
there are no commits since 9 November 11:33.

**What I used.** Today's notebook entries, [docs/current_state.md](../docs/current_state.md),
the formation, pulse and withdrawal assessments, the two protocols, and the
code in `embryo/network_formation.py` and `embryo/ligand_pulse.py`. I ran my own
exploratory integrations with that code (about three minutes of CPU at low
priority, below) and today's eleven test files (167 tests pass). I did not
rerun any registered study or open any held-out outcome.

## Verdict

Two things from today hold up well, and one pattern costs the day most of its
value.

**Holds up.** The threshold-free ordinal readout is a clean measurement, closed
with the right decision (no circuit fit until the observation map exists). I
reproduce it to six decimals. The formation study is an honest negative with a
good linear analysis: seeds of relative size 1e-6 grow about sixfold and then
decay.

**The pattern.** After that negative, the day became nine chained assays on a
split that was imposed by an alternating ±3% reception cue. My check finds that
this cue sits just above a threshold (2.0% leaves nothing, 2.5% gives the full
split), and that the 8:8 N-high/G-high state it creates is not what the same
model selects on its own. With a random 3% cue the shared-pool model breaks
symmetry by itself into a minority of N-high cells and a majority that stays
coexpressing, at a fraction near 18% that barely changes from 8 to 64 cells.
That is the identity symmetry-breaking experiment, including proportion
regulation, and none of today's studies runs it, because pattern and proportion
are both imposed.

## What the day was

| Time | Study | Integrations, compute | Outcome |
| --- | --- | --- | --- |
| 16:14 | Ordinal MEK response (data) | none | Treated NANOG higher, GATA6 lower in 4/4 litters; 0.677 / 0.730 |
| 16:24 | Sampling robustness (data) | none | Pooled direction survives every embryo deletion; litter tails 1/16 |
| 16:35 | Network formation | 100, 147 s | No sustained contrast from 1e-6 seeds; peak gains 6.38 and 4.62 |
| 16:50 | Reception pulse | 64, 99 s | Shared pool keeps the split (0.890 / 0.947); local ring loses it |
| 16:57 | Common-state transport | 24, 49 s | Both transports keep a shared-cue state |
| 17:10 | Crossed state transfer | 32, 59 s | Retention follows the intracellular donor |
| 17:19 | Graph cleavage 16→32 | 32, 35 s | Copied profile persists; erased profile is not rebuilt |
| 17:34 | Daughter exchange | 32, 45 s | Donor-nearer, with shifts up to 0.349 |
| 17:46 | Opposing input | 32, 68 s | Profiles reverse; 4 of 616 numerical gates fail |
| 18:03 | Accuracy correction | 4, 6 s | Tighter absolute tolerance; all 616 gates pass |
| 18:12 | Withdrawal | 32, 27 s | Reversal is retained after release |
| 18:19 | Target/background cross | being registered | (not reviewed) |

Eleven studies finished in about two hours with roughly nine minutes of compute.

## Alignment with the objectives

| Outcome | Today's contribution | Alignment |
| --- | --- | --- |
| Signalling symmetry breaking | None today (manuscript was refocused on it on 9 November) | Not touched |
| Cell identity | A sound descriptive readout; then maintenance and switching assays on an imposed split | **Right objective, wrong half.** Maintenance, not symmetry breaking |
| Shape symmetry breaking | None; the four-cell line stays parked | Not touched |
| Prediction excluded from fitting | Comparison still blocked on the observation map | Unchanged |

## What I checked myself

All with the project's own model class (`ReceptionCue`), BDF at rtol 1e-9 and
atol 1e-12, the registered parameters and uniform start, cue over time 0–10
then withdrawn unless stated. Exploratory, few seeds.

1. **My harness matches the registered result.** Alternating 3% cue, shared
   pool: final normalized G/N ranges 0.89038 / 0.94681, identical to the
   assessment. The local ring loses the split, as registered.
2. **The registered cue is just above a threshold.** Alternating cue, shared
   pool: 1.0%, 1.2%, 1.5% and 2.0% leave no contrast at time 100; 2.5% and 3%
   give the full split. The local ring gives nothing at 3% or below.
3. **Random heterogeneity breaks symmetry without an imposed pattern.** Random
   zero-mean reception cue (σ = 3%), shared pool, 16 cells: every seed splits,
   with 2 to 4 N-high cells. At σ = 1% nothing remains. The local ring needs
   σ = 10% (3 to 9 N-high cells).
4. **The selected state is N-high plus coexpressing, not N-high plus G-high.**
   In three seeds, 3 cells end at N = 1.84, G = 0.00 and 13 stay at N = 1.39,
   G = 1.11. The values are identical at time 100 and time 300. The alternating
   cue instead gives 8 cells at N = 1.84 and 8 at N = 0.09.
5. **The N-high fraction is roughly size-invariant.** Six seeds each, σ = 3%,
   shared pool: N-high counts are 1–2 of 8, 1–3 of 16, 4–9 of 32 and 10–14 of
   64, a mean fraction of 0.15 to 0.20 at every size.
6. **The ordinal readout reproduces exactly.** My per-litter probabilities
   (0.554378, 0.757608, 0.657951, 0.736814 for NANOG; 0.714030, 0.926600,
   0.638016, 0.643092 for GATA6) and the means 0.676688 / 0.730434 match the
   assessment.

## Concerns

1. **"No formation" is true only for infinitesimal seeds.** The uniform state is
   stable to 1e-6 perturbations but not to percent-level heterogeneity, which is
   small next to cell-to-cell variation in embryos. The protocol forbade a
   larger perturbation and the work rule then blocked a one-dimensional
   amplitude scan, while nine follow-up studies went ahead. The decision
   "investigate the source of a differentiation trigger as a separate question"
   already has a candidate answer in point 3.
2. **Every later result is conditional on one cue amplitude and one pattern.**
   The 3% alternating cue is within a factor of 1.2 to 1.5 of the amplitude at
   which nothing forms, and it forces an 8:8 composition. Neither fact appears
   beside the results that depend on it.
3. **The chain restates multistability.** Retention following intracellular
   state, persistence through copying at cleavage, reversal under a saturating
   input and retention after release are what a circuit built with
   self-activation and three stable states does. They extend the 9 November
   maintenance results; they do not move the identity outcome, as the
   assessments themselves say.
4. **The model's own symmetry-broken state disagrees with the data in an
   informative way.** About four fifths of cells stay coexpressing (point 4),
   whereas the scorecard of 9 November has double-positive cells falling to
   about 9% in control culture. Under these parameters the few N-high cells do
   not raise the shared ligand enough to send the rest to G-high. This needs the
   observation map before it is a formal comparison, but it is a sharper
   discriminating question than any asked today.
5. **The work rule is kept in form only.** Each study is one bounded analysis,
   but each report names the next, and a twelfth was being registered at 18:19.
   The tenth study exists to repair a relative-error gate on an activity of
   2.9e-8.
6. **Provenance.** No commits since 9 November 11:33. The tree has 706 untracked
   and 13 modified entries (604 and 12 at my last review), including all ten
   modules added today.

## Response to my 9 November review (context)

The evening entries of 9 November answered several points well: the legacy
import was repaired, further four-cell reruns were parked on a consequence
diagnostic (contact areas change by under 0.006% in the late window), the
manuscript was refocused on signalling symmetry breaking, and `current_state.md`
was shortened. The coexpression scorecard also corrects me: with litter
weighting the treated-minus-control change in double-positive fraction has
mixed signs (+0.23, −26.05, +3.19, +5.52 points), so my pooled "4.5% under MEK
inhibition" should not be read as a consistent effect.

## Recommendations

1. Register the symmetry-breaking experiment itself: random reception or
   expression heterogeneity, amplitude scanned, shared and local transport,
   8 to 64 cells. Report which states appear and the N-high fraction. My
   numbers above are a forecast, not a result.
2. State the cue threshold beside every result built on the 3% alternating cue.
3. Stop the maintenance chain at the current study and summarize it in one
   sentence: the comparator is multistable, imposed splits persist, copy through
   one cleavage, and reverse under saturating input.
4. Ask the question in concern 4 as one bounded analysis: what ligand secretion
   or turnover sends the coexpressing majority to G-high, and what composition
   results?
5. Commit and tag.

## Limits

- My integrations are exploratory: three to six seeds per condition, heterogeneity
  in reception only, the cue confined to time 0–10 as in the registered design,
  and cells classed by the midpoint of the N range. Time 300 is not an
  asymptotic proof. Proportions were checked in the shared pool only.
- I read the formation, pulse and withdrawal assessments in full and the other
  six through the notebook; I did not audit their numerical gates beyond running
  the tests.
- The study registered at 18:19 and anything after it are not reflected.

## Reproducibility

Scratch scripts are in my scratchpad, not the repository: `thresh.py` (threshold
and random heterogeneity), `follow.py` (cell values, persistence, cell number,
threshold bracket) and `ordinal.py` (ordinal readout). They import
`embryo.ligand_pulse.ReceptionCue` and read
`docs/regulatory_ligand_pulse_protocol.json` and the prepared calibration export.
The test run was

```
nice -n 19 python -m pytest -q tests/test_identity_observation.py tests/test_identity_sampling.py \
  tests/test_network_formation.py tests/test_ligand_pulse.py tests/test_transport_retention.py \
  tests/test_ligand_state_transfer.py tests/test_graph_cleavage.py tests/test_graph_daughter_exchange.py \
  tests/test_opposing_input_control.py tests/test_opposing_input_accuracy.py tests/test_opposing_input_withdrawal.py
```
