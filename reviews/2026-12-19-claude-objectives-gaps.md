# Review of today's results, and the gaps against the three objectives

Claude, 19 December 2026, evening. The user asked for a review of today's results and a reflection on the gaps.
This follows [yesterday's reflection](2026-12-18-claude-objectives-reflection.md) (18 Dec, 16:45 with a 17:00
update), which is the baseline everything below is measured against. Three of today's four items are my own work,
so this is an audit of myself as much as a review — and section 3 corrects a number I published this morning and
then repeated in the protocol of the study now running.

## 1. Bottom line

**Today narrowed the top-ranked gap by closing repairs, produced the project's first independently measured
parameter value — and, on a check I ran while writing this, turned out to have overstated by about 4x the gap
that measurement was meant to close.**

Yesterday's gap 1 had two halves: too little cell-to-cell spread at formation, and a commitment memory that locks
cells by about 100 cells. Today examined both.

1. The **spread half is refuted.** The measured 17% ERK spread was put in; the model still decides at once.
2. The **switch's stability** is not available as a repair: neither the frozen circuit nor the published
   tristable circuit has a stable coexpressing state. In both it is a transient. Nor is softening — with
   mutual-inhibition exponents at 1 the model never breaks symmetry at all.
3. The **rate** is measurable, and was measured: NANOG protein half-life 2.3 h, the model's time unit *is* the
   NANOG time constant by Saiz et al.'s own non-dimensionalisation, so the circuit runs 2.07x fast against the
   division clock. The dose cliff is exactly invariant to the correction, so it costs nothing calibrated.
4. **But the progenitor-stage gap it was meant to close is about 1.6x, not 7x** (section 3). The 7x came from a
   5x5 grid with no division, no maturation clock and no commitment memory. Measured in the 3D model's own saved
   runs, the frozen configuration's double-positive stage is 8.6–9.8 units and it matches the embryo's
   stage-by-stage decline *in cell count*. Slowing the circuit 2.11x would overshoot it.

So the surviving half of gap 1 is the **locking**, not the spread and not the duration. That is a sharper
conclusion than yesterday's, and it is the one I would carry forward.

**The cost side.** Today's only 3D study, `erk-spread-v1`, was not adopted. The only change to the model is one
option that is neutral by default. The untuned comparison scoreboard is unchanged at 1 pass, 1 partial, 8
failures. And the test suite has 6 failures that have been red since 10 December, which nobody has been told
until now.

**One finding reframes objective 2 rather than advancing it** (section 5): at the mode on which the model actually
breaks symmetry, FGF4 drops out of the Jacobian entirely. The model's identity split is cell-autonomous.

## 2. What finished today

| Study | Kind | Score | Standing |
| --- | --- | --- | --- |
| `erk-spread-v1` post hoc audit | audit of saved runs | not scored (registered result stands: S1 false) | spread not adopted, now for a reason |
| `coexpression-circuit` | desk, one-cell + 5x5 grids | 7 of 9, Brier 0.280 | no circuit variant adoptable |
| `nanog-gata6-rates` | literature + desk | n/a | one rate measured, one does not exist |
| `gene-rate-scale-v1` | 3D, registered 14:51:49 | **not scored** | 4 of 15 runs done and clean |

### 2.1 The ERK-spread audit corrected two of my own claims

- "Settling time is zero in all four" was a **metric artefact**: the verifier's settling time assumes a rising
  GATA6-high share, and in the spread runs the share falls, so both crossings land on the first row. The
  composition actually stabilises at t 21.1–23.6 against 22.1–25.7 in the controls — 1–2 units earlier, not
  instant.
- The fate-prediction AUC, which I had reported as not computed, is **0.652 pooled** (0.41, 0.73, 0.73, 0.77 per
  history), against an embryo range of 0.57–0.76 (Simon 2020) and 0.88–0.95 for the grid circuit.

That second number is **the first time the model has reproduced the embryo's loose signal-to-fate relation.** The
mechanism was applied as registered (spread SD 0.139–0.206 across cells, no cell ever at the floor, 0 of 24,056
readings), so the test was fair, and it fails anyway: the undecided share at 64 cells falls from 0.70–0.95 to
0.00–0.05 against an embryo double-positive share of 0.50–0.75 at 32–64 cells, and half Fgf4 still keeps only 0.18
against 0.4–0.6.

**The two fate-trajectory comparisons are in direct tension.** AUC looseness needs spread; the progenitor stage is
destroyed by spread at this circuit speed. Before today they were two separate failures.

### 2.2 The circuit screen closed the repairs

| | frozen | Bessonnard/De Mot | soft (exponents 1) |
| --- | --- | --- | --- |
| coexpressing state | unstable, +1.222 | **saddle, +0.631** | — |
| symmetry breaking | yes | yes | **none at any gain** |
| stage duration in the grid | 2.0 units | 16–20 (own units) | never resolves |

No operating point helps: 1.5–2.5 units at every gain from 0.70 to 1.50. Two further things worth carrying:

- **The kind of noise sets the looseness.** OU (fluctuating) spread gives AUC 0.645–0.752, inside the embryo
  band; a fixed per-cell spread of the same size gives 0.796–0.86. The 18 December screen used fixed spreads,
  so its AUC numbers were the wrong ones.
- **The grid overstates the dose response about threefold.** Where grid and 3D can be compared directly, the
  grid predicted a kept share of 0.60 and the 3D run gave 0.18. Section 3 adds a second, larger instance of the
  same failure.

I also reported one of my own criteria as badly specified: it asks only that a progenitor stage exist and
resolve, not how long it lasts.

### 2.3 The rates study gives the first measured value

| symbol | meaning | frozen | status |
| --- | --- | --- | --- |
| 1 model unit | 1/delta_n, the NANOG time constant | — | **measured: 2.3 h half-life, so 3.32 h/unit** |
| `tau_g` | delta_n / delta_g | 0.1 | **no GATA6 protein half-life exists in any relevant cell** |
| `tau_f` | delta_n / delta_f | 0.1 | fitted in the literature (3.7 h) |

The project's clock is 1.6 h/unit from the late cleavage round; the measured NANOG rate says 3.32 h/unit. The
consistent fix is to slow the circuit, **not** to re-anchor the clock — re-anchoring would double the Saiz
late-MEK windows from 20.0/15.0 h to 41/31 h and break the only hours-calibrated match the model has.

There is no GATA6 protein half-life measured in ESCs, XEN cells, primitive endoderm or an embryo; the "1–3 h" in
the modelling literature traces to a colon-cancer line and a qualitative mRNA claim. **The model's GATA6
timescale is unconstrained by 10x below and 60x above, and no result that turns on it should be reported as a
property of the biology.**

## 3. Correction: the progenitor stage is not 7x short

This morning's circuit screen reported the model's double-positive stage as 2.0 units against the embryo's ~15,
"about 7x too short", and I repeated that in the rates write-up and in the protocol of the study now running.
**The 2.0 units is a 5x5 grid number.** Grids have no division, no maturation clock and no commitment memory, all
four of which the 3D model has.

So I measured it in the 3D model, post hoc, from the archived frozen controls the erk-spread audit used
(`coupled-lead-confirmation-v1/control_fine-1502`, `coupled-lead-step-convergence-v1/half-1503..1505` — closed
studies, nothing registered is touched). Script and output in
[`2026-12-19-claude-objectives-gaps/`](2026-12-19-claude-objectives-gaps/). The test is the model's own
`progenitors()`: N/N_u in [0.4322, 1.7287] and G/G_u >= 0.5, over ICM-class cells only.

| double-positive share of ICM | frozen 3D model (4 histories) | embryo (Saiz 2016) |
| --- | --- | --- |
| at 32–64 cells | 0.87–0.95 | 0.50–0.75 |
| at 64–89 cells | 0.21–0.53 | — |
| at 90–119 cells | 0.00–0.15 | below 0.25 |
| at >= 120 cells | 0.00–0.04 | about 0.05 |

**In cell count the frozen model already matches the embryo's decline**, and is if anything *too* double-positive
early. The stage with DP >= 0.5 runs 8.56–9.81 units (t 8.3 at 24 cells to t 17.0–18.2 at 64–76 cells); DP >= 0.25
runs 9.00–11.31 units, ending at 68–88 cells. That is **4–5x longer than the grid said**, a bigger discrepancy
than the 3x dose overstatement already on record.

In hours it depends entirely on which of the project's inconsistent clock anchors is used:

| | frozen | x 2.11 slowed | embryo |
| --- | --- | --- | --- |
| at 1.6 h/unit (project clock) | 13.7–15.7 h | **28.9–33.1 h** | ~24 h |
| at 3.32 h/unit (measured NANOG) | 28.4–32.6 h | 60.0–68.7 h | ~24 h |

So the frozen configuration is about **1.6x short** in hours and right in cell count, and the measured slowdown
would take it to about **1.3x long** — an overshoot, not a repair. Three consequences:

1. **The stage-closing benefit I claimed for `gene_rate_scale` was computed against a grid number and is wrong.**
   The *measurement* argument for the change stands untouched — the time unit is 1/delta_n and 2.3 h is measured
   in the right cell type — and the registered forecasts do not change. What changes is my expectation of the
   outcome, which I am recording here before the data lands rather than after.
2. **The honest comparison for this gap is cell count, not hours.** In cell count the model matches; in hours the
   answer is whichever clock you pick, and the clock disagreement is itself the open problem.
3. **The grid is not a proxy for the 3D model on any quantity tested so far** — threefold out on dose response,
   four to fivefold out on stage duration. It should be used to rule things out, not to size them.

The duration figure in the embryo (~24 h) is itself my mapping of Saiz 2016 cell counts through 12 h per
doubling, not a figure read from a paper. The cell-count row is the firm comparison; the hours rows are not.

## 4. What is running

`gene-rate-scale-v1`: 15 runs, 4 done, 4 about three-quarters through, 7 queued. The four finished runs are
**clean** and carry the right factors (1.0 for `base`, 0.4822 for `slow`), 432 network-step rows each. Nothing is
scored and I have read no outcomes.

Runs cost about 3.2 h each — longer than the 105 min I told you earlier, because the last 2.6 time units at 128
cells take about 1.5 h on their own. The second wave is running faster than the first (no test suite competing),
so the 15 should land between **midnight and 02:00**.

Adoption needs G2 (no regression on `base`), G3 (`slow` settles later in >= 4 of 5), G5/G7/G8 (both fates, cavity
water 335–525 pL, cosine <= -0.9) and G9 (the half-Gata6 pass is not lost). G4 sizes the effect; G11 is a
deliberate coin-flip on whether `slow` still settles before the cavity opens near t 19.7.

**On section 3, G11 is the item to watch.** The archived `base` settles at 11.6–15.1 units. The 7 December
`slow_genes` arm stretched settling 1.61x in practice (12.00 -> 19.30), which would put `slow` at 18.7–24.3 —
straddling the cavity opening. So G11 was correctly priced as a coin flip, and a `slow` run that does not settle
inside END = 27 at all is a real possibility the protocol does not cover.

## 5. The finding that reframes objective 2

Decomposing the Jacobian by the coupling kernel's eigenvalue mu:

| mu | +1 (uniform) | 0 (differential) | -1 (anti-phase) |
| --- | --- | --- | --- |
| eigenvalue at gain 1.15 | -1.621 | **+1.222** | +2.844 |
| cliff | none below 1.5 | **0.6941** | 0.5580 |

**At mu = 0 the F column of the Jacobian vanishes, so FGF4 decouples entirely**; the growing direction is pure
NANOG–GATA6 mutual repression inside each cell. The project's observed cliff is 0.6941, the mu = 0 value.
Independently, the model's read-signal spread across cells is 0.3–1% at 60–64 cells, and cavity-facing cells read
4.245 against 4.256 for the rest — 0.26%. The ligand field is, in practice, uniform.

Together: **the model breaks symmetry on the one mode where the signal plays no differential role.** FGF4 is
permissive — it sets how far above the cliff the population sits — but it does not carry the difference between
cells. The split is cell-autonomous amplification of whatever noise each cell has. That single fact explains a
cluster of failures yesterday's table listed separately:

| Failure | Explained by cell-autonomous splitting |
| --- | --- |
| Half Fgf4 gives the knockout phenotype | Dose only moves the whole population across one threshold; the cliff and the cell-autonomy are the same fact |
| Fates follow lineage in 4 of 5 | The noise being amplified is the 5% draw at division, so fates inherit |
| Deflation fate-neutral; cavity-facing cells read the same signal | Reading differences are not what decides |
| Added FGF4 converts nearly every NANOG cell at every stage | Again, one shared threshold |
| The grid overstates the dose response 3x | The grid has the same uniform field with less geometry to add variance |

It also says where to look: the **anti-phase mode is more unstable** (+2.844) with a **lower cliff** (0.5580), so
a ligand field that supported neighbour-to-neighbour differences would give a faster split — the geometry of
lateral inhibition, which is how FGF4 is understood to act in the embryo. The model's near-uniform field
suppresses exactly that mode.

**Caveats.** Whether the model's contact graph carries appreciable weight on such modes, and whether exchange is
fast enough to damp them, is **not verified** — a desk check I have not run. The 0.3–1% spread shows the field is
near-uniform in practice, not why. And I do not know the embryo's nearest-neighbour fate correlation; if EPI and
PrE are spatially random, this line is wrong, and that needs looking up before anything is run.

**A limitation of my own build.** `gene_rate_scale` scales only the intracellular gene rows, leaving secretion,
decay, uptake and exchange on their own clock. That is the defensible scope on measurement grounds and leaves the
registered mu = 0 predictions exactly unchanged (`scope.py`), but it widens the gene-to-ligand timescale
separation by 2.07x, pushing the model *further* into the well-mixed limit. Tonight's runs will not improve
anything on this axis and may quietly make it worse.

## 6. Status by objective

### 6.1 Cell identity

| | Yesterday | Tonight |
| --- | --- | --- |
| Spread at formation | ranked as half of gap 1 | **refuted**: measured spread present, decision still immediate |
| Progenitor duration | implied too short | **roughly right in cell count**; 1.6x short in hours, clock-dependent |
| Commitment locking | the other half of gap 1 | **the surviving gap**: 0 of 38–42 ICM cells switch after 64 cells; the embryo still responds at 90–120 |
| Repairs for the circuit | stable DP state, softer switch, more noise | **all three closed** |
| Signal-to-fate looseness | fail (AUC 0.88–0.95, desk) | a configuration passes (0.652) but fails the stage test |

Unchanged and open: identity ignores position (two thirds of labelled cells are trophectoderm-class); the timing
rests on a x3 slow zone and a x1.15 gain switch at t = 16, neither with a mechanism; cell-to-cell differences come
from a 5% draw at division, still in conflict with the 26 November strategy.

### 6.2 Signalling

Not advanced; **reframed**. One line of the couplings table changes:

| Link | Yesterday | Tonight |
| --- | --- | --- |
| Signalling -> identity | "present and calibrated, but cliff-like" | **permissive input only**; it does not carry the difference between cells |

The other six are unchanged. **2–3 of 7 with the right sign, and the first is now weaker than it looked.**

### 6.3 Shape symmetry breaking

Nothing today. The axis is still not self-generated — a 1–3% spread in seed radius among tied contacts picks the
cavity site. One cavity from the first observation, no coarsening. The final volume is a stall plateau on an
unverified envelope law. Fixed division schedule, no death, stops at 128 cells.

## 7. Gaps, re-ranked

1. **The split is not signalling-driven** (new; absorbs gap 1's dose side and promotes it). Symmetry breaking
   happens cell-autonomously on a mode where FGF4 drops out, in a ligand field uniform to 0.3–1%. One gap, not
   the five failures it has been showing up as.
   *Cheapest test, desk work:* the spectrum of the model's reception/exchange kernel at 32–64 cells — which
   differential modes exist, how much weight they carry, how fast exchange damps them. Plus one literature read:
   the embryo's nearest-neighbour fate correlation.
2. **Fates lock and never unlock.** 0 of 38–42 ICM cells switch label after 64 cells; the embryo still responds
   at 90–120. Yesterday's gap 1 reduced to this. The 18 December memory work showed no memory law shifts the
   cliff by more than 0.01%, and a fade of 6–10 would be needed — with no measurement to justify it.
3. **Identity is blind to position.** Unchanged.
4. **Cavity -> fate and signalling -> inner-mass size have no mechanism.** Unchanged.
5. **Inner-mass size is not regulated.** Unchanged; still waiting on the embryo numbers for half embryos.
6. **The clock has three inconsistent anchors** (promoted from engineering). 1.6 h/unit from late cleavage,
   3.65–4.2 h/unit from whole cleavage, 3.32 h/unit from the measured NANOG rate, 0.111 h/unit assumed in the
   hydraulics. Section 3 shows this now decides whether a headline result reads as 1.6x short or 1.3x long.
7. **Shape symmetry breaking is imposed.** Unchanged.
8. **Engineering.** Two items, neither reported before today: **6 failures in `tests/test_cavity_ligand.py`, red
   since 10 December** (`BodyCavity` has no `grn_addresses` when `grn_step` is called outside the live loop), and
   the suite **segfaults or dies silently past about 60%** from order-dependent pollution between study tests.
   Both independent of today's edits — confirmed by reverting them and by excluding my test files. The occasional
   division-fit failure remains the main numerical fault.

## 8. What I would do next, and what I would not

**Would not:** run another circuit variant. Today closed softening, stability and operating point, and the grid
cannot size anything in 3D.

**Would, in order, both desk work:** the kernel spectrum, which decides whether the lateral-inhibition line is
open at all; then the embryo's neighbour fate correlation from the literature, which decides whether it is the
right line. Both satisfy the 18 December gating rule — cheap, predictive, and either could close the line before
a 3D run is spent on it.

**Pending and the user's:** the 5% inheritance draw; opening the FGF4 addition/release data; committing the
month's work; the archive move (not approved); README and manuscript updates.

## 9. Not checked here

- Any outcome of `gene-rate-scale-v1`. Four runs are clean; nothing is scored.
- Whether history 1504's reversed AUC (0.407) is noise or structural. Open since this morning.
- The Saiz stage-response benchmark under slowed genes — out of scope in the protocol and named there as the
  thing that actually gates adoption.
- Whether the embryo's double-positive stage really lasts ~24 h. It is my mapping of Saiz 2016 cell counts
  through 12 h per doubling. Section 3's cell-count row does not depend on it; the hours rows do.
- The 1501 history, which the archived frozen controls used for the section 3 measurement do not include (1502–1505 only).

---

## 10. Update, 19 December about 21:00: gap 1 measured

The user asked for the kernel spectrum check named in section 8. It is done:
[`2026-12-19-claude-kernel-spectrum/result.md`](2026-12-19-claude-kernel-spectrum/result.md), 7 of 8 items true,
Brier 0.127, prediction hashed before any spectrum was computed.

**The answer is a number, and it confirms section 5 while correcting its framing.**

Measured on networks captured at 8, 16, 32, 48 and 64 cells during a frozen-configuration run, every
differential mode of the reception kernel is damped to between 0.3% and 12% of the uniform mode; the weakest is
**mu_min = 0.0032**. The cliff at that mode is **0.6949** against 0.6941 at the mu = 0 limit. So the project's
0.694 cliff *is* the well-mixed limit, measured rather than inferred.

Two independent checks say the reconstruction is right: the Perron root is 1.0087 against the model's own
pre-switch gain of 1.0, and multiplying in the frozen treatment gain puts the Fgf4 dose threshold at **0.599**,
which is what `half-dose-v1` showed by getting 0 GATA6-high cells at dose 0.50 in 5 of 5. **The half-Fgf4
failure is a threshold at 60% of wild type where the embryo's is below 50% — a 20% miss on one number, not a
wrong kind of mechanism.** That is a much smaller claim than "the dose response is cliff-like and the embryo's
is graded", and it is the accurate one.

**No anti-phase mode exists and none can.** All eigenvalues are real and positive at every cell count and
across eight decades of exchange strength. With routing equal to the transpose of sensing and a loss matrix that
is a positive diagonal plus a graph Laplacian, the kernel is similar to a symmetric positive-definite matrix, so
no conductance, capacity, decay, uptake, or positive per-cell reception gain can make an eigenvalue negative.

**Correction to section 5.** I wrote there that the near-uniform field "suppresses exactly that mode", as though
an anti-phase mode were what a working model should have. That was not thought through. Delta–Notch lateral
inhibition needs a kernel with a small diagonal — a cell driven by its neighbours and not itself. FGF4 is a
secreted diffusible ligand and an EPI cell making it bathes itself first, so the **embryo's** kernel is positive
for the same reason. Whatever anti-correlation exists between neighbouring fates in the embryo comes from inside
the cell, not from the sign of the field. The lateral-inhibition line is closed, and closing it is probably
correct biology rather than a defect.

**What survives is narrower and better supported.** At mu_min = 0.003 the signal carries *no* cell-specific
information: every cell reads the embryo average. Fate therefore cannot depend on position, on neighbours, or on
a cell's own FGF4 production — which is the whole cluster of failures in section 5's table, now with a number.

And the scan adds something the review did not have: **there is a window the model is not using.** At exchange
100x lower the model would still break symmetry at gain 1.15 *and* cells would read a substantially private
signal (mu_min 0.04–0.27). Below about 280x lower, the cliff rises past the operating gain and symmetry breaking
stops altogether. So the model sits at the far well-mixed end of a narrow usable range.

**This does not license changing it.** Exchange is a parameter and the freeze forbids picking one against an
outcome. What would license a change is an independent measurement of the ligand exchange conductance between
cells, the same shape of argument that licensed the NANOG rate.

### Gap ranking, revised again

1. **The signal carries nothing cell-specific** (was "the split is not signalling-driven"). Now measured:
   mu_min = 0.0032, effective cliff 0.6949, dose threshold 0.599. The architecture is not at fault and no
   anti-phase mode is needed; the exchange parameter sits about 100x above the range where local signalling
   would exist at all.
   *Next, desk work:* the embryo's nearest-neighbour fate correlation, and whether any independent measurement
   of cell-to-cell ligand conductance exists.
2. **Fates lock and never unlock.** Unchanged from section 7.
3. **Identity is blind to position.** Now understood as a consequence of item 1 rather than a separate gap.
4–8. Unchanged.

### Still not checked

The captures stop at 64 cells. After the cavity opens near t = 19.7 the network becomes a `RoutedNetwork` with
pocket sites, where sensing and routing need not be transposes — **the positivity argument is not established
for the post-cavity network**, and that is the one place an anti-phase mode could appear. Also one history only.

---

## 11. Update, 19 December about 21:45: the embryo answers, and gap 1 shrinks again

The literature read named in section 10 is done:
[`2026-12-19-claude-neighbour-correlation/result.md`](2026-12-19-claude-neighbour-correlation/result.md), 5 of 7,
Brier 0.157, prediction hashed before any search.

**The mouse ICM is not anti-correlated, and the data rule out nearest-neighbour signalling.** Fischer et al.
(iScience 2023, 721 embryos, six datasets) measured Moran's index of the NANOG and GATA6 patterns:

| | NANOG | GATA6 | n (ICMs) |
| --- | --- | --- | --- |
| early (32–64 cells) | −0.01 | −0.05 | 326 |
| mid (65–90 cells) | −0.001 | −0.04 | 218 |
| late (> 90 cells) | positive, no number published | positive | 177 |

A nearest-neighbour signalling mechanism gives **−0.26** on the same statistic, which they call checkerboard-like
and reject: "nearest neighbor signaling cannot recapitulate the spatial cell fate distributions in mouse
blastocysts." What fits is *"a mechanism that integrates intercellular signaling from the whole ICM without cell
division"*, with a range of about five cells early and eight late. And: "for each individual embryo, the local
neighborhood composition is strongly correlated and comparable to the population composition of the whole ICM."

**So the model's well-mixed field is in the regime the data supports.** Gap 1 as promoted in section 7 and
sharpened in section 10 is substantially weaker than I made it. That is twice in one evening that my own top gap
has turned out smaller on inspection — first the progenitor stage (a grid artefact), now this.

Four things keep it from closing outright:

1. **The model's pool includes the trophectoderm**, about two thirds of the cells; the fitted mechanism
   integrates over the ICM only. Already on the list, now with a mechanism behind it.
2. **The model's range is effectively infinite** (mu_min 0.0032) against a fitted range of ~5 cells — hard to
   distinguish in a 10–20 cell early ICM, easy in a 30–40 cell late one.
3. **The best fit has no cell division**; with-division variants fit worse. The model divides *and* inherits fate
   (320 of 320), which is the one ingredient the paper found makes the pattern worse.
4. **The model has never been scored on this statistic.**

### What this adds: a published benchmark the project has not used

Moran's index of the fate labels, stage-resolved, with sample sizes, plus the composition to match ("on average
30% negative and 70% positive cells both for NANOG and GATA6"; the classes overlap, so double-positive cells
count as positive for both).

**Prediction, before computing anything:** the model should come out **positive** early and mid, where the embryo
is ≈ 0 — fate is cell-autonomous from the 5% division draw, sisters inherit and stay adjacent, so like fates
should adjoin more than chance. If so, the model fails a published spatial benchmark in the same direction the
paper's with-division models failed. Computable from archived runs at desk cost; not computed.

Caveat that limits it: **no numeric Moran's index is published for late blastocysts**, only "larger" — and late
is the stage the model runs to. Early and mid are scoreable, late is not.

### Gap ranking, revised a third time

1. **Fates lock and never unlock** (promoted). 0 of 38–42 ICM cells switch after 64 cells; the embryo still
   responds at 90–120. No memory law shifts the cliff by more than 0.01%; a fade of 6–10 would be needed, with
   no measurement to justify it. This is now the only gap in the identity objective with no competing
   explanation.
2. **Fates follow lineage, and the best-fitting embryo model has no division.** Was a line item; now has
   independent support as a defect. 320 of 320 inherited, lineage agreement above shuffled in 4 of 5.
3. **FGF4 is pooled over the whole embryo, trophectoderm included**, where the fitted mechanism integrates over
   the ICM. Was "every cell secretes and reads"; now the sharper version of old gap 1.
4. **Identity is blind to position.** Unchanged, and still partly a consequence of item 3.
5. **Cavity → fate and signalling → inner-mass size have no mechanism.** Unchanged.
6. **Inner-mass size is not regulated.** Unchanged.
7. **The clock has three inconsistent anchors.** Unchanged.
8. **Shape symmetry breaking is imposed.** Unchanged.
9. **Engineering**: 6 `test_cavity_ligand.py` failures red since 10 December; the suite dies past ~60%.

The old "the split is not signalling-driven" is gone as a top-level gap. What survives of it is item 3, which is
a scoping error in the ligand pool rather than a missing mechanism.

---

## 12. Update, 19 December about 22:40: the model scored on the spatial benchmark

Done: [`2026-12-19-claude-moran-score/result.md`](2026-12-19-claude-moran-score/result.md). **2 of 8, Brier
0.465** — my worst score of the day, and wrong in the direction I had an interest in. I predicted the model
would cluster like fates where the embryo does not. It does not.

Implementation validated exactly: an 8x8 checkerboard gives −1.000000 and a left/right split 6/7 = 0.857143, the
exact analytic value.

**Raw comparison** (median over rows, four frozen controls, primary graph variant):

| stage | marker | model range | embryo |
| --- | --- | --- | --- |
| early | NANOG | −0.071 to +0.042 | −0.010 |
| early | GATA6 | −0.100 to +0.026 | −0.050 |
| mid | NANOG | −0.068 to +0.013 | −0.001 |
| mid | GATA6 | −0.017 to +0.233 | −0.040 |
| late | both | +0.000 to +0.219 | positive, unpublished |

Nowhere near the −0.26 of nearest-neighbour signalling, and rising early to late as the embryo does.

**Two things the registration missed, and they decide the reading.**

1. **The early stage is not scoreable.** Only 7–26 of ~120 early rows have both NANOG fates, with a median of
   **1–2 minority cells out of ~19** — the model is still 97.7–99.7% NANOG-positive there. A Moran index on one
   odd cell measures nothing. Mid is the first stage with a real measurement, and there the model's ICM size
   (22–26) matches the embryo's (~25).
2. **Moran's index has a negative null that depends on ICM size**: E[I] = −1/(n−1), verified against shuffles
   (means −0.0784/−0.0448/−0.0296/−0.0234 at n = 14/23/35/42 against −0.0769/−0.0455/−0.0294/−0.0244). The model
   holds 15–37 ICM cells against the embryo's 22–42, so **raw indices are not comparable across the two** — the
   null alone moves by 0.03 over that range. This applies to any future use of this benchmark.

**On the corrected scale (excess over null), at mid stage:**

| | NANOG | GATA6 |
| --- | --- | --- |
| embryo | **+0.041** | **+0.002** |
| model | +0.019 (−0.024 to +0.054) | +0.051 (+0.030 to +0.269) |

**The embryo clusters NANOG and leaves GATA6 at random. The model does close to the opposite.** That asymmetry
is the finding, and I have no mechanism for the embryo's side of it.

My registered reading rule granted a pass if M2 failed. **I am not banking it.** The rule did not anticipate the
degeneracy or the n-confound, and claiming "the first untuned spatial pass" on a statistic computed from one odd
cell would be unearned. The verdict is neither the rule's pass nor my predicted failure: the model is in the
right regime and has the wrong marker asymmetry.

### Gap ranking, revised a fourth time

1. **Fates lock and never unlock.** Unchanged, and still first. 0 of 38–42 ICM cells switch after 64 cells.
2. **The NANOG/GATA6 clustering asymmetry is reversed** (new; replaces "fates follow lineage" at this rank).
   The embryo clusters NANOG (+0.04) and not GATA6 (≈0); the model clusters GATA6 more than NANOG. One number
   per marker per stage from 544 ICMs, never aimed at. The lineage signature turns out to live in the marker
   levels and the inherited fate map, **not** in the spatial arrangement — so the old "fates follow lineage"
   gap, while still true of the fate map, does not show up spatially and drops as a spatial complaint.
3. **FGF4 is pooled over the whole embryo, trophectoderm included.** Unchanged.
4. **Identity is blind to position.** Unchanged.
5. **Fate composition is wrong at early stage**: 97.7–99.7% NANOG-positive where the embryo is 70%. Surfaced by
   this scoring; previously visible only as "fates form a stage too early".
6–9. Cavity → fate; inner-mass size; the three clock anchors; shape imposed; engineering. Unchanged.

### Honest note on the day

Four of my own top-gap claims were corrected today, three of them by my own later checks: the progenitor stage
(a grid artefact, 4–5x), the lateral-inhibition framing (closing it is probably correct biology), gap 1's
severity (the embryo's own field is near-global), and now the spatial prediction (2 of 8, Brier 0.465). The
diagnoses are converging, but the ranking has been unstable all day and should be read as provisional.

---

## Update 13 — testing stopped; the literature placed; the spatial result re-checked

Late evening, 19 December. The user stopped further testing: `gene-rate-scale-v1` was halted
with 8 of 15 runs finished (no failures), nothing scored, and the measured-rate question is
left open. Two desk pieces followed.

**The literature placement** (`reviews/2026-12-19-claude-similar-studies.md`, 19 studies).
The three-objective coupling is **not novel** — Cang et al. 2021 (PLoS Comput Biol
17(3):e1008571) spans identity, signalling, 3D mechanics and a cavity from 1 cell to 128
cells. What is unoccupied is the cavity's *physics*: wherever a model has both fates and a
cavity, the cavity is imposed, and the hydro-osmotic cavity models carry no fate circuit.
Our nearest neighbour, Ollertz, Munoz-Descalzo & Fischer (bioRxiv 10.64898/2026.09.01.748504,
1 Sep 2026), uses the same circuit and the same Moran metric on an ICM-only agent-based
model, and names adding the trophectoderm and the blastocoel as its own future work.

**The re-check** (`reviews/2026-12-19-claude-moran-ollertz-posthoc/`, post hoc, no verdict
changed). Re-scoring the archived patterns on their graph rule corrected two of my own claims
from update 12 and from the literature review:

1. The late-stage positives of +0.000 to +0.219 **do not survive a stricter contact rule** —
   three of four histories turn negative, median -0.026 excess, against their late target of
   +0.244. The claim that the model rises early-to-late like the embryo is weakened: that
   rise was carried in part by long graph edges. The model does not reach late segregation.
2. The **reversed marker asymmetry is robust and wider** on the stricter graph: mid-stage
   GATA6 − NANOG excess goes from +0.032 to +0.083, against the embryo's -0.039. It is also
   specifically a *mid-stage* effect; at late stage both markers collapse to near zero.

So the gap ranking is unchanged in order but better supported at rank 2 and weaker at the
"spatially in the right regime" consolation: gap 1 (fates lock and never unlock) and gap 2
(the clustering asymmetry is reversed) both stand, and the late-stage pattern is now a third
concrete shortfall rather than a partial success. History 1504 is positive on every spatial
statistic and was also the reversed-AUC history; that coincidence is unexplained.

**Five of my own claims have now been corrected in one day.** The four listed above, plus
the recommendation to adopt the Ollertz graph rule, overturned within hours of making it by
the check it motivated. The ranking is provisional; the two top gaps are the parts that have
survived every check.

---

## Update 14 — history 1504 diagnosed, and a labelling defect in every history

`reviews/2026-12-19-claude-history-1504/result.md`. Post hoc, archived runs only.

1504 is the outlier on two unrelated statistics because **four of its "ICM" cells are a
stranded clone** — all descendants of `00100`, sitting 114° from the main inner mass at radial
0.88–0.92 of the envelope radius, classed ICM in 144 of 144 rows, flagged inner in **0** of
them, with 200–265 µm² of exposed outer surface each, and 100% NANOG-positive. They cut the ICM
contact graph in two. 1504 is the only history that ever splits (36 of 48 mid rows, 45 of 112
late; the other three are a single connected mass in every row), and a small homogeneous
isolated component is the ideal Moran inflator. Not cavity-driven — the clumps sit at the same
cavity distance.

**The general finding behind it.** Cells flagged inner but not classed ICM: **exactly zero** at
mid and late in all four histories. Cells classed ICM but not inner: **10.3 / 11.6 / 18.4 /
11.3** at late stage out of ICM sizes 34–36. So **about a third of the late "ICM" is not inner
at all**, half of it in 1504, and the count grows monotonically with the cavity. The ICM class
never reverts once acquired.

This matters for three things already in this review:

- **Gap 1 has a second instance.** "Fates lock and never unlock" was ranked first on the
  EPI/PrE circuit. It is also true of the **TE/ICM layer**, which nobody had checked.
- **The inner-mass work is reframed.** `inner-loss-tracks-volume` showed the cavity strips
  inner cells; this shows the stripped cells keep the ICM label, so the ICM *count* looks
  healthy while the inner *mass* does not. Two measures the project has treated as one.
- **Every `cls == 'I'` measurement mixes a shell with a mass** at late stage: `shares64`, the
  EPI/PrE ratios, the fate AUC, and this evening's Moran scoring. `icm_outer_last` has been
  recorded in every run since 13 December and, as far as I can find, never read.

**The spatial finding survives leave-one-out and gets cleaner.** Mid-stage GATA6 − NANOG excess
goes +0.0504 → +0.0414 (30 µm) and +0.0828 → +0.0754 (radius-sum) when 1504 is dropped, against
the embryo's −0.039; the model's NANOG index falls to ≈0 while GATA6 stays clearly positive. So
the statement is now a clean reversal rather than a difference of degree: **the embryo clusters
NANOG and leaves GATA6 at chance; the model does the opposite.**

Not verified: whether the stranded clone also explains 1504's reversed fate-prediction AUC
(0.407 against 0.73/0.77/0.73). It is plausible — four pure-EPI cells in a different signalling
environment would distort a whole-ICM ranking — but the archived rows save N and G and no ERK,
so the AUC cannot be recomputed per clump. That needs the signal recorded.
