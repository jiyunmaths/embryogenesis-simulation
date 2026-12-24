# Result: the spectrum of the model's ligand reception kernel

Claude, 19 December 2026, about 21:00. Desk work on networks captured from a live run; no change to the model
or to any registered file. Prediction registered at 20:05 and hashed (`prediction.sha256`, sha256
`c3af350b…cfd7`) before any spectrum was computed.

**Score: 7 of 8 items true, Brier 0.127.** The one miss (K7) is a factor, not a direction.

## 1. Bottom line

1. **The model's ligand field is well-mixed to 0.3%.** Every differential (cell-to-cell) mode of the reception
   kernel is damped to between 0.3% and 12% of the uniform mode; the weakest is 0.0032. Every cell reads
   essentially the embryo-wide average FGF4 concentration.
2. **No anti-phase mode exists, and none can.** All eigenvalues are real and strictly positive at every cell
   count, and they stay positive across eight decades of exchange strength. This is structural: with routing
   equal to the transpose of sensing and a loss matrix that is a positive diagonal plus a graph Laplacian, the
   kernel is similar to a symmetric positive-definite matrix, so a negative eigenvalue is impossible for **any**
   conductance, capacity, decay or uptake — and for any positive per-cell reception gain, fate-dependent or not.
3. **This reproduces the project's cliff.** The first mode to go unstable is the most-damped one, and its cliff
   is 0.6949 against 0.6941 at the mu = 0 limit — a 0.1% difference. The 0.694 cliff the project has been
   measuring for two days *is* the well-mixed limit.
4. **It cannot be fixed by tuning exchange.** Giving cells a substantially private signal (mu_min ~ 0.5) needs
   exchange cut about 280x, and by then the cliff has risen above the operating gain, so **symmetry breaking
   stops altogether**. The usable window is narrow and the model sits at its far end.
5. **My own reading rule over-reached and I am correcting it** (section 5). "If K2 holds the lateral-inhibition
   line is closed" is right, but I wrote it as though closing it were a defect. It may be correct biology: a
   diffusible ligand that bathes its own producer gives a positive kernel in the embryo too.

## 2. What was computed, and the check that it is right

From networks captured at 8, 16, 32, 48 and 64 cells during a frozen-configuration run (seed 1502, dt 0.0625,
`capture.py`), the quasi-steady map from per-cell NANOG to per-cell read signal:

    K = diag(gain) * Sense * A^-1 * Route * diag(secretion),
    A = diag(bulk_decay .* capacities) + diag(receptor' uptake) + length_squared * Laplacian

normalised by its Perron root, so mu_1 = 1 is the uniform mode. K plays the role of `w` in
`RegulatoryNetwork`, and the cliff per mode comes from the same `jac_mode` used in the rates study (copied
verbatim; it reproduces 0.6941 at mu = 0, 0.5580 at mu = -1 and no cliff below 1.5 at mu = +1).

**The reconstruction checks out two independent ways.**

- The Perron root is **1.0087 at every cell count**, against the model's own pre-switch signal gain of 1.0 — a
  0.9% match on a quantity I did not fit.
- Multiplying by the frozen treatment gain (1.15 from t = 16) gives an effective gain x dose of **1.1600**, and
  dividing the cliff by it puts the model's Fgf4 dose threshold at **0.599**. `half-dose-v1` ran dose 0.50 and
  got 0 GATA6-high cells in 5 of 5 histories, which is what a threshold at 0.60 predicts. The knockout
  phenotype at half dose is therefore a threshold sitting at 60% of wild type where the embryo's is below 50%,
  not a different kind of mechanism.

## 3. The spectrum

| n | t | Perron root | mu_2 (largest differential) | mu_min | any negative | slowest extracellular mode / circuit |
| --- | --- | --- | --- | --- | --- | --- |
| 8 | 4.50 | 1.0087 | +0.0481 | +0.0152 | no | 8.3x |
| 16 | 6.75 | 1.0087 | +0.0457 | +0.0053 | no | 8.3x |
| 32 | 9.00 | 1.0087 | +0.0450 | +0.0038 | no | 8.3x |
| 48 | 12.50 | 1.0087 | +0.0929 | +0.0032 | no | 8.3x |
| 64 | 16.50 | 1.0087 | +0.1214 | +0.0032 | no | 8.3x |

At 8–32 cells *every* differential mode is below 0.05. At 48 and 64 a handful rise above it (4 of 63 at 64
cells, up to 0.121) — poorly connected cells whose ligand exchanges less freely — but the cliff is set by the
*lowest* mu, so those do not matter to when the split happens. The largest imaginary part is exactly zero at
every cell count, and the symmetrised form has all-positive eigenvalues with condition number 66 to 315.

The one miss: the slowest differential extracellular mode relaxes at 10.1 per unit against the circuit's
+1.222, i.e. **8.3x faster, not the >= 10x I forecast** (K7, p 0.60). Adiabatic elimination of the field is
therefore justified but by less margin than I claimed. Under `gene_rate_scale` 0.4822 the circuit slows to
+0.589 and the separation widens to **17.1x**, which is 2.06x — confirming K8 and, quantitatively, the caveat in
this evening's review that the slowed arm pushes the model further into the well-mixed limit.

## 4. The scan: structural, not a parameter choice

Eight decades of exchange strength on the 32-cell geometry (`scan.py`):

| exchange x | mu_2 | mu_min | any < 0 | cliff(mu_min) | breaks symmetry at gain 1.15? |
| --- | --- | --- | --- | --- | --- |
| 1e-4 | +0.994 | +0.895 | no | none below 1.5 | **no** |
| 1e-3 | +0.989 | +0.762 | no | none below 1.5 | **no** |
| 1e-2 | +0.834 | +0.271 | no | 0.7840 | yes |
| 1e-1 | +0.321 | +0.0363 | no | 0.7033 | yes |
| **1e+0 (the model)** | +0.0450 | +0.00376 | no | 0.6950 | yes |
| 1e+2 | +0.00047 | +0.00004 | no | 0.6941 | yes |
| 1e+4 | +0.0000 | +0.0000 | no | 0.6941 | yes |

Two things this settles:

- **No eigenvalue turns negative anywhere in the range.** As exchange goes to zero, mu_min saturates at 0.897 —
  the ratio of the smallest to the largest per-cell loss rate, which is what K becomes when it is diagonal. The
  reachable interval is (0, 0.897]; the anti-phase half-line is unreachable.
- **There is a usable window the model is not using.** Between about 1e-2 and 1e-1 the model would still break
  symmetry at gain 1.15 *and* cells would read a substantially private signal (mu_min 0.04–0.27). The model runs
  about 100x above the top of that window. Below it, symmetry breaking is lost entirely by exchange ~3.6e-3.

## 5. Correcting my own reading rule

The registered rule said: if K2 holds, "the lateral-inhibition line is **closed**", and the next move is to read
the embryo's nearest-neighbour fate correlation. The first half holds. But I wrote the rule as though an
anti-phase mode were the thing a working model should have, and that was not thought through.

Delta–Notch lateral inhibition needs a kernel whose diagonal is small — a cell must be driven by its neighbours
and not by itself. FGF4 is a secreted diffusible ligand: an EPI cell making it bathes itself first. So the
**embryo's** FGF4 kernel is positive too, for the same structural reason. The anti-correlation between
neighbouring fates in the embryo, to whatever extent it exists, has to come from inside the cell — mutual
repression plus asymmetric reception — not from the sign of the field.

So the finding is not "the model lacks lateral inhibition". It is narrower and better supported:

> **At mu_min = 0.003 the signal carries no cell-specific information at all.** Every cell reads the embryo
> average. Fate therefore cannot depend on position, on neighbours, or on a cell's own FGF4 production — and
> the model's failures line up with exactly that: fates follow lineage, position is ignored, the cavity is
> fate-neutral, and dose acts as one global switch.

That is the section 5 claim of this evening's review, now with a number on it, and the scan shows it is a
property of where the exchange parameter sits rather than of the model's architecture.

## 6. Scorecard

| # | statement | forecast | outcome | value |
| --- | --- | --- | --- | --- |
| K1 | One site per cell, identity sensing and routing at 32 and 64 cells | 0.70 | true | `AmountRegulatoryNetwork`, m = n, sense = I at all five counts |
| K2 | Every eigenvalue real and strictly positive; no anti-phase mode | 0.85 | true | max abs imaginary 0.00e+00; positive over eight decades |
| K3 | Route = Sense-transpose | 0.65 | true | exact to 1e-12 |
| K4 | mu_min <= 0.05 | 0.70 | true | 0.0152 to 0.0032 |
| K5 | mu_2 < 0.5 | 0.60 | true | 0.045 to 0.121 |
| K6 | mu_min falls from 32 to 64 cells | 0.60 | true | 0.0038 -> 0.0032 (nearly flat) |
| K7 | Slowest differential extracellular mode >= 10x the circuit rate | 0.60 | **false** | 8.3x |
| K8 | `gene_rate_scale` leaves the extracellular rates untouched | 0.90 | true | 8.3x -> 17.1x, ratio 2.06 |

Seven true, Brier 0.127.

## 7. What follows

1. **Do not tune the exchange.** It is a parameter, the freeze forbids picking it against an outcome, and the
   scan shows the window is narrow enough that any choice inside it would be a fit. What would license a change
   is an independent measurement of the ligand exchange conductance between cells — the same shape of argument
   that licensed the NANOG rate. The project has measured conductances before (the December water-outlet bound),
   but that is the water path, not the ligand path.
2. **Read the embryo's nearest-neighbour fate correlation.** If EPI and PrE are spatially random, a well-mixed
   field is the right model and the gap is elsewhere; if they are anti-correlated or clustered, the field has
   to carry something. This is the cheap literature read and it should come before anything is run.
3. **A checkable by-product, not run here.** The kernel puts the model's Fgf4 dose threshold at 0.599. Doses of
   0.65 and 0.55 should fall on opposite sides of it. That is a sharp prediction from a measurement, and it is
   the kind of thing that would test the kernel picture rather than tune it.

## 8. Limits

- One history (1502) and one configuration. The kernel depends on geometry, so other histories will differ in
  the third digit, not in the regime; I did not check that.
- Captures stop at 64 cells. The cavity opens near t = 19.7 and the network then becomes a `RoutedNetwork` with
  pocket sites, where sensing and routing need no longer be transposes. **The positivity argument is not
  established for the post-cavity network**, and that is the one case where an anti-phase mode could in
  principle appear.
- The quasi-steady treatment of the field rests on the 8.3x separation, which is the item I forecast wrongly.
  It is adequate but not large.
- The signal gain from t = 16 is applied outside the captured network object, so the Perron root reported here
  is the kernel's own contribution; the effective gain x dose quoted in section 2 multiplies it in by hand.
- The claim that FGFR2 is upregulated in primitive endoderm, used in section 5, is from memory and **was not
  checked against a source today**. It belongs in the literature read, not in the conclusions.
