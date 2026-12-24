# Measured NANOG / GATA6 rates, and what they do to the frozen circuit

Claude session, 19 December 2026. Desk work: literature only, no runs. Follows
[the coexpression-circuit study](../2026-12-19-claude-coexpression-circuit/result.md),
which closed with "a slower circuit is adoptable only with an independently measured rate".
Scripts and output in this folder (`predict.py`, `predict2.py`, `*-output.txt`).

## Result

**One of the two rates is measured in the right cells and fixes the model's time unit;
the other does not exist. The measured NANOG half-life says the circuit runs about
2.2x too fast, and the model's own cleavage schedule says the same thing once you
anchor on the whole of cleavage rather than its last round. The dose cliff is exactly
invariant to the slowdown, so the correction is free. It closes roughly half the
progenitor-stage gap on its own, and most of the rest only if GATA6 is as slow as
NANOG, which nobody has measured.**

## 1. What the model's time constants mean

Saiz et al. 2020 Appendix 1 non-dimensionalises the circuit with concentrations in
units of K_n and **time in units of 1/delta_n**, the NANOG degradation rate. So in
`embryo/regulation.py`:

| symbol | meaning | frozen value | implies |
|---|---|---|---|
| 1 model unit | 1/delta_n, the NANOG time constant | — | NANOG half-life = ln2 units |
| `tau_g` | delta_n / delta_g | 0.1 | GATA6 decays **10x faster** than NANOG |
| `tau_f` | delta_n / delta_f | 0.1 | FGF4 decays 10x faster than NANOG |

These are not free dials: each is a ratio of two measurable protein decay rates.

Saiz et al. publish only the *reduced* one-equation model (their Box 1), which is the
`tau_g, tau_f -> 0` limit — GATA6 and FGF4 adiabatically eliminated. I checked that
`RegulatoryNetwork.reduced_rhs` reproduces that equation exactly (0.60346064 both ways
at x = 3.7). So **`tau_g = 0.1` is a numerical stand-in for the published adiabatic
limit, not a measured GATA6 rate**: the escape eigenvalue saturates at +1.49 as
`tau_g -> 0` and is already +1.222 at 0.1, i.e. within 20% of that limit. The appendix
gives no numeric value for any of delta_n, delta_g, delta_f, and no provenance for them.

## 2. The rates, and how good each one is

| Quantity | Value | Source | Verdict |
|---|---|---|---|
| **NANOG protein half-life** | **2.3 h** | Abranches 2013 Fig 3A, cycloheximide 100 ug/ml, mESC (E14tg2a, TNG-A, Nd) | **measured, right cell type** |
| NANOG mRNA half-life | ~4 h | same, Fig 3B, actinomycin D, >=2 replicates | measured |
| OCT4 protein | stable over 6 h, no number | same | measured |
| VNP reporter protein | 1.8 h | same | measured |
| **GATA6 protein half-life** | **nothing in ESC, XEN, primitive endoderm or embryo** | — | **no measurement exists** |
| GATA6, nearest value | 7 h control / 4 h with dbcAMP; ~6 h in a time course | Nakagawa 1997, gastric cells, cycloheximide 40 ug/ml | wrong cell type |
| GATA6L, phospho-forms | the more phosphorylated form's half-life "was more than twice that" of WT; **numbers only in the Fig 6G-H plot**, none in the text | Chitforoushzadeh 2016 Fig 6, HT-29 colon adenocarcinoma, cycloheximide 50 uM, nonlinear least squares | wrong cell type, no number |
| the "1-3 h" modellers use | cited to Elatmani 2011 + Chitforoushzadeh 2016 | Ramirez-Sierra & Sokolowski 2024, Table 3 (uses 2 h) | **not supported for these cells**: Elatmani reports qualitative *Gata6 mRNA* destabilisation by Unr, with no half-life; Chitforoushzadeh is HT-29 |
| FGF4 protein half-life | 3.7 h (13158 s) | same, Table 4, bounds 300-28800 s | **fitted, not measured** |
| DP residence time in the embryo | **not reported** | Kim-Yip 2025 | **does not exist** |
| fate predictable from live traces | 87% at 6 h, 100% at 9 h after the 32/64 division | Kim-Yip 2025 Fig 2E | measured (a classifier, not a residence time) |

I went looking for the live-imaging number first, because it is the quantity the
progenitor-stage criterion is really about. It is not published. Kim-Yip et al. image
endogenous NANOG-mCherry and GATA6-eGFP for 40-48 h at 15-30 min resolution in seven
wild-type embryos (155 ICM lineages), and still report no per-cell DP duration: "DP" is
a k-means label on min-max-normalised traces, and the only dynamics reported are
slope-sign counts. Their traces are normalised per movie, so no rate can be recovered
from the figures. The 6 h / 9 h classifier accuracy is the closest thing to a timing
number in the paper, and it is an upper bound on when fate becomes *predictable*,
not on when the DP state ends.

*(Note on reserved data: this is the paper behind the project's NG-1..NG-7 datasets.
Per [kim-yip-reserved-exposure] the published lineage results already describe reserved
NG-1/3 and NG-6, so nothing new was unblinded. What I read was timing and imaging
methods, not per-embryo outcomes.)*

## 3. What the measurement does to the model

Measured NANOG half-life 2.3 h => **1 model unit = 2.3/ln2 = 3.32 h**.

The project's working map is 1.5-1.6 h/unit. Checking where that comes from turned up
something that matters more than the comparison: **`division_schedule` is strongly
non-uniform**, so no single hours-per-unit map fits it. Interval between wave starts,
and the span over which each wave's cells divide:

| wave | cells after | wave starts at | span | interval to next |
|---|---|---|---|---|
| 0-2 | 2, 4, 8 | 1.5, 3.0, 4.5 | 0 (instantaneous) | 1.5 |
| 3 | 16 | 6.00 | 0.75 | 1.5 |
| 4 | 32 | 7.50 | 1.50 | 2.0 |
| 5 | 64 | 9.50 | 7.00 | 7.5 |
| 6 | 128 | 17.00 | 7.50 | — |

Early doublings take 1.5 units, late ones 7.5 — a 5x compression of the early embryo.
The 1.5-1.6 h/unit figure anchors on the late round alone (7.5 units at ~12 h). Anchor
instead on the whole of cleavage — 1 cell to 128 over 23 units, against E0.5 to E4.5
(~96 h, the first two mouse divisions being the slow ones) — and you get ~4.2 h/unit;
at a flat 12 h per doubling it is 3.65. So:

| anchor | h per unit | status |
|---|---|---|
| hydraulics (`time_unit_s = 400 s`) | 0.111 | assumed in code |
| late cleavage round only (7.5 units, ~12 h) | 1.5-1.6 | the project's working map |
| **whole of cleavage (23 units, 84-96 h)** | **3.65-4.2** | derived from the same schedule |
| **NANOG decay (1/delta_n, measured)** | **3.32** | **measured, and it is the definition of the unit** |

NANOG vs hydraulics is x 30 (the "hydraulic clock x14 off" note in
[constants-check-2026-12-08] compared against 1.6 h, hence 14).

### Which anchor to keep, and what actually has to change

The studies observe waves 5-6 (32 to 128 cells), where 7.5 units per doubling at
1.6 h/unit gives 12 h — correct. So **inside the observed window the project's
1.5-1.6 h/unit is the right clock**, and it is also what makes the Saiz late-MEK
windows come out at exactly 20.0 h (R4) and 15.0 h (R6). Simply re-anchoring the clock
to 3.32 h/unit would double those windows to 41 h and 31 h and break that match. So the
measurement must NOT be applied as a relabel of hours per unit.

What the measurement actually says is that **the circuit runs 2.07x too fast relative
to the division clock**: a late doubling takes 7.5 units and 12 h, so one unit is 1.6 h,
so the model's NANOG time constant is 1.6 h where the measurement says 3.32 h. The
consistent fix keeps the 1.6 h clock, the cleavage schedule and every hours-calibrated
experiment, and instead multiplies **all three circuit rates** by 1.6/3.32 = **0.48**.

There is no existing knob for this. `gene_time_scale` multiplies `tau_g` only
(`live_cavity.py:2330`), which is the GATA6 ratio, not the overall speed. A global
factor on the GRN right-hand side would have to be added.

Multiplying every rate by a constant scales all eigenvalues without changing any sign,
so this moves neither the cliff nor the fixed points — only the speed.

A separate problem the schedule check turned up, which no clock choice fixes: the model
compresses early divisions 5x relative to late ones (1.5 units vs 7.5), whereas real
mouse divisions after the first two are roughly uniform at 10-12 h. **The schedule is
wrong in shape, not just in scale.** It happens not to matter for studies that observe
only waves 5-6.

In hours, the frozen circuit asserts (at 1.5 h/unit):

| | model | best available measurement | |
|---|---|---|---|
| NANOG half-life | 1.04 h | 2.3 h (mESC, cycloheximide) | **2.2x too fast** |
| GATA6 half-life | 0.104 h (6.2 min) | none in a relevant cell; 4-7 h in gastric cells | unconstrained, plainly implausible |
| FGF4 half-life | 0.104 h (6.2 min) | 3.7 h (fitted) | ~36x too fast |

## 4. The slowdown is free: the cliff does not move

**The dose cliff sits at gain x dose = 0.6941 at every value of `tau_g` and `tau_f`
I tried (0.001 to 2.0).** This is exact, not numerical luck: in the differential mode
the instability condition is the sign of the 2x2 determinant numerator
`1 + 2 * slope * S^2 * N / (1+N^2)^2`, which contains no tau. Slowing GATA6 and FGF4
changes only the *rate* of escape, never the dose at which escape begins.

That matters for the freeze: the dose-response calibration the project has already
accepted (cliff 0.694, GATA6 fold at S = 2.0881, half dose below threshold) is
untouched by this change. The slowdown buys time without spending calibration.

## 5. Predicted progenitor stage

Stage duration scales as 1/lambda, the differential-mode escape eigenvalue. The
grid study measured 2.0 units at `tau_g` 0.1 against a linear estimate of 0.88, so I
carry that 2.27x factor through unchanged and scale by lambda ratios (section 6 tests
whether that is legitimate).

| scenario | tau_g | lambda | stage (units) | stage (h) | vs embryo ~24 h |
|---|---|---|---|---|---|
| as frozen | 0.10 | +1.222 | 2.00 | 3.2 | 0.13x |
| **circuit x 0.48 (measured NANOG rate)** | 0.10 | +0.589 | 4.15 | **6.6** | **0.28x** |
| + GATA6 as slow as NANOG | 0.87 | +0.299 | 8.18 | 13.1 | 0.55x |
| + GATA6 half-life 3 h | 1.30 | +0.244 | 10.03 | 16.1 | 0.67x |
| + GATA6 half-life 7 h (gastric) | 3.04 | +0.145 | 16.82 | 26.9 | 1.12x |

Hours are unchanged whether you read this as a slower circuit on a 1.6 h clock or as the
same circuit on a 3.32 h clock; only the implementation and what else breaks differ
(section 3). Reaching 24 h needs `tau_g` = 2.56 as well, i.e. a GATA6 half-life of
5.9 h — inside the gastric range, nowhere near anything measured in an embryo.

So the measured NANOG rate alone takes the gap from 7.5x short to 3.6x short. Getting
inside a factor of 2 needs the GATA6 rate as well, and that one is not measured.

## 6. Retrodiction: the slow-genes arm already run

`fate-timing-screen-v1` (7 Dec) ran `slow_genes` at `gene_time_scale` x 10, i.e.
exactly `tau_g` = 1.0. The eigenvalue calculation predicts the resolving phase
stretches by **2.11x**, with no fitting and without having been shown that result.

| | base (`tau_g` 0.1) | `slow_genes` (`tau_g` 1.0) |
|---|---|---|
| settling time, median | 12.00 | 19.30 |
| settling time, range | 3.50 | 6.20 |

A 2.11x stretch fits both medians if the circuit's effective start is t0 = 5.42
(durations 6.58 -> 13.88). Divisions start at t = 1.5 and the seal completes at t ~ 7,
so t0 ~ 5.4 is plausible but is *inferred here, not independently known* — this is a
consistency check, not a clean prediction. The spread is a cleaner test, since it needs
no t0: predicted 3.50 x 2.11 = 7.39 against a measured 6.20, about 20% out.

That the screen found `slow_genes` still settling well before the cavity opens at
t = 19.7 is exactly what 2.11x predicts; its protocol's guess that "x 20 would probably
pass" is also what the scaling gives.

## 7. Where the symmetry breaking actually comes from

A by-product worth recording. Scanning the coupling-kernel eigenvalue mu:

| mu | +1 (uniform) | 0 (differential, global) | -1 (anti-phase) |
|---|---|---|---|
| lambda at gain 1.15 | -1.621 | +1.222 | +2.844 |
| cliff | none below 1.5 | 0.6941 | 0.5580 |

At mu = 0 the F column of the Jacobian vanishes entirely, so FGF4 decouples and
`tau_f` cannot affect lambda at all (confirmed: tau_f 0.1 and 0.87 give identical
+1.2220). **The frozen circuit therefore breaks symmetry cell-autonomously**, through
NANOG-GATA6 mutual repression at a fixed external signal; the signal only sets the
operating point. Cell-cell coupling is not what splits the population — it is what
positions it relative to the cliff. The project's observed cliff of 0.694 is the mu = 0
value, as expected under global coupling; under contact coupling the most anti-phase
mode available would put the cliff lower.

## 8. Verdict against the freeze

The freeze accepts a new setting only if independently measured, or if it explains
two results it was not chosen against.

- **A global circuit-speed factor of 0.48 — all three rates slowed 2.07x, clock and
  cleavage schedule untouched: clears the bar.** It rests on one direct cycloheximide
  measurement in the right cell type (mESC) plus the non-dimensionalisation Saiz et al.
  already publish, under which one model unit *is* 1/delta_n. It was not chosen against
  any outcome of this project. It moves no calibrated quantity: uniform rate scaling
  changes no eigenvalue sign, so the cliff stays at 0.6941, and the hours-calibrated
  MEK windows stay at 20.0 h and 15.0 h because the clock does not move. It needs a new
  option on the GRN right-hand side; `gene_time_scale` is the wrong knob (it is tau_g).
- **`tau_g` 0.1 -> ~0.87 (GATA6 as slow as NANOG): does not clear the bar.** There is
  no GATA6 protein half-life measured in ESCs, XEN cells, primitive endoderm or
  embryos. The "1-3 h" in the modelling literature traces to a colon-cancer line and
  to a qualitative mRNA claim. Adopting it would be tuning with a citation attached.
- The second clause is weak support at best: the eigenvalue scaling retrodicts the
  `slow_genes` arm (section 6) and the erk-spread escape cut (4.19 -> 0.88 units,
  19 Dec), but both are consequences of the same calculation rather than two
  independent results.

**So: slow the whole circuit by the measured factor; do not touch the GATA6 ratio, and do not re-anchor the clock.** That is one change, measured, free in
calibration, and it leaves the stage 3.6x short of the embryo rather than 7.5x.

## 9. What would settle the GATA6 question

A cycloheximide chase on GATA6 in mouse ESCs or XEN cells would decide it in one
experiment, and none appears to exist. Short of that the honest position is that the
model's GATA6 timescale is unconstrained from below by 10x and from above by 60x, and
no simulation result that turns on it should be reported as a property of the biology.

The thing actually worth asking for is the DP residence time. Kim-Yip et al. have the
data to measure it — endogenous reporters, 15-30 min resolution, 155 lineages — and
chose to report cluster labels instead. Their traces are min-max normalised per movie,
so the number cannot be recovered from the published figures.

## Sources

- [Abranches E, Bekman E, Henrique D (2013) PLoS ONE 8(3):e59928](https://journals.plos.org/plosone/article?id=10.1371%2Fjournal.pone.0059928) — NANOG protein 2.3 h, mRNA ~4 h, Fig 3. (Correction: PLoS ONE 9(6):e101028, not read.)
- [Kim-Yip RP et al. (2025) Curr Biol 35(17):4106-4120.e7](https://pmc.ncbi.nlm.nih.gov/articles/PMC12406577/) — live NANOG/GATA6 reporters; no DP residence time; 87%/100% classifier accuracy at 6 h/9 h.
- [Saiz N et al. (2020) eLife 9:e56079](https://pmc.ncbi.nlm.nih.gov/articles/PMC7513828/) — the circuit; Appendix 1 non-dimensionalisation; alpha 10, K 0.9, n = m = 2; no delta values.
- [Ramirez-Sierra MA, Sokolowski TR (2024) arXiv:2402.15330](https://arxiv.org/html/2402.15330) — Table 3 (NANOG and GATA6 2 h, mRNA 4 h), Table 4 (FGF4 3.7 h, fitted).
- [Chitforoushzadeh Z et al. (2016) Sci Signal 9(431):ra59](https://pmc.ncbi.nlm.nih.gov/articles/PMC4914393/) — GATA6L cycloheximide chase in HT-29; half-lives only in Fig 6G-H.
- [Nakagawa Y et al. (1997) FEBS Lett](https://febs.onlinelibrary.wiley.com/doi/10.1016/S0014-5793%2897%2900443-2) — gastric GATA-6 half-life 4 h / 7 h.
- [Elatmani H et al. (2011) Stem Cells 29(10):1504-1516](https://doi.org/10.1002/stem.712) — Unr destabilises *Gata6 mRNA*; qualitative, paywalled; no half-life visible.

---

## Addendum, same day: the change was built and registered

`gene_rate_scale` added to the model as a neutral-by-default option (1 reproduces the
frozen configuration): `embryo/extracellular_amount.py` (the parameter, applied to the
gene rows of `rhs` and `jacobian` only), `embryo/pocket_body.py` (the `RoutedNetwork`
overrides and the live path), `embryo/live_cavity.py` (`LiveCavityParams`, `kinetics`,
`grn_options`). 15 tests in `tests/test_gene_rate_scale.py`, including an implicit
integration step so a wrongly scaled Jacobian would show up.

Two things the build caught:
- Putting the new field in `AmountRegulatoryNetwork.parameters` broke
  `test_amount_coordinates_match_frozen_vector_field_and_similarity_jacobian`: that dict
  is a shared contract with the older concentration-coordinate hierarchy, which forwards
  it to `RegulatoryNetwork`. The field is now carried separately and added explicitly in
  `with_geometry`.
- Scaling only the gene rows (not all three rates) gives **exactly the same** eigenvalue
  at mu = 0, because the F column of the Jacobian vanishes there — so the prediction in
  section 5 is unaffected by the narrower, more defensible scope. It differs only for
  coupled modes, where a fast ligand makes escape slightly faster (`scope.py`).

Study `gene-rate-scale-v1` registered 14:51:49 with 12 pins and 12 forecasts
(`docs/gene_rate_scale_protocol.md`), 15 runs launched: `base` (the regression guard),
`slow` (factor 0.4822) and `slow_gata6_half`, histories 1501-1505. The reading rule and
the deliberately even-odds forecast G11 — whether `slow` still settles before the cavity
opens — are fixed in the protocol. The Saiz stage-response benchmark is explicitly out
of scope and named as the follow-up.
