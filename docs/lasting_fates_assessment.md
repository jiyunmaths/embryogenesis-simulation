# lasting-fates-v1: assessment

Claude session, 26 November 2026. Registered protocol: `lasting_fates_protocol.json` (sha `ef1d050b…`). Design: `lasting_fates_protocol_DRAFT.md`; build: `lasting_fates_build_notes.md`. The run used the registered command once, on 26 November 08:01–08:44 (2,589 s, 4 workers, nice 19, CPU only). Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/lasting-fates-v1`. Log and scoring: `archive/study-launches/2026-11-25-lasting-fates/run/`.

## Outcome

**Qualified.** All 20 gates pass. The independent scorer reproduces every item and the Brier score (0.14499) exactly. **9 of 10 items hold; L9 fails.**

The question was whether N and G fates last while noise never stops. At calibrated white noise they do, comfortably. Slow (coloured) noise at matched variance raises switching **8 to 14 times**. Even then, labels hold over one day (P24 ≥ 0.988), but not over hundreds of units (K400 0.82–0.86).

## Items (fine level; the coarse level gives the same outcomes)

| Item | Rule | Value | Outcome | Forecast |
|---|---|---|---|---:|
| L1 | none, Ω25, CV .15: P24 ≥ .99 | 0.99919 | holds | .93 |
| L2 | none, Ω25, CV 0: P24 ≥ .99 | 0.99918 | holds | .80 |
| L3 | Kin2 x0.5, Ω25, CV .15: P24 ≥ .99 | 0.99964 | holds | .75 |
| L4 | vsn1 x2, Ω25, CV .15: P24 ≥ .99 | 0.99954 | holds | .85 |
| L5 | none, Ω25, CV .15: K400 ≥ .90 | 0.9557 | holds | .85 |
| L6 | CV .15: r(Ω25) > r(Ω100), all kinetics | none .0117 > 0; Kin2 .0049 > .0013; vsn1 .0062 > .0026 | holds | .70 |
| L7 | coloured r ≥ 2 × white r, ≥ 2 of 3 | none 13.6×; Kin2 8.4×; vsn1 14.1× | holds (3/3) | .60 |
| L8 | Ω25: r(CV .30) ≤ r(CV 0), all kinetics | none .0062 ≤ .0111; Kin2 .0016 ≤ .0059; vsn1 .0042 ≤ .0049 | holds | .55 |
| L9 | none, Ω25, CV .15: dN ≤ .05 | 0.0677 | **fails** | .85 |
| L10 | every white batch: P24 ≥ .98 | min 0.99918 | holds | .65 |
| Checks | all pass | 20/20 | holds | .80 |

r is switches per labelled cell per 100 units, in the window t = 200–600. One unit is the protein lifetime, about 3.3 h, so 7.25 units is 24 h.

## Gate values

| Gate | Value | Limit |
|---|---:|---:|
| Projection-hit fraction, white batches (max) | 0.0509 | 0.10 |
| Projection-hit fraction, coloured (reported) | 0.227 | – |
| Projection rate | 3.17e-3 | 5e-3 |
| Budget | 1.0e-13 | 1e-10 |
| Fine/coarse class fraction, t = 200 / 600 | 0.0078 / 0.0026 | 0.03 |
| Fine/coarse mean level | 0.0019 | 0.03 |
| η mean square; autocorrelation (exact 0.3675) | 1.0028; 0.3695 | ±0.02 |
| Replay against noise-gain-settled-v1 A | identity | – |
| References: endpoint, class agreement, order, solver | 3.7e-13, 0.9998, 1.98 / 2.00, 2.1e-9 | as v1 |

**Disclosure:** the largest white hit fraction, 0.0509, is just above the 0.05 limit used before feasibility. The study qualifies because the limit was raised to 0.10 before registration. That change was disclosed at the time, after the pilot-seed feasibility value of 0.0489. Under the old limit this run would have been unqualified because of a count that does not measure error. The projection rate, which is the error measure, stays at 63% of its limit.

## Readings (as fixed at registration)

- **L1 and L5 hold.** Once formed, fates in the published circuit last across a day and for hundreds of units at calibrated white noise. Maintenance under white noise is not the gap. This says nothing about commitment or embryos.
- **L2 holds as well as L1.** Gain spread is not needed to *hold* fates (P24 0.99918 with no spread, 0.99919 with it). Spread mainly speeds formation: median formation time at Ω25 is 15.7, 11.1 and 7.6 units at CV 0, 0.15 and 0.30.
- **L3 and L4 agree with L1.** Kin2 x0.5 and vsn1 x2 do not weaken maintenance at Ω25. Kin2's late N→G swaps from noise-gain-map show up as a direction, not a rate (below).
- **L7 holds in all three kinetics.** White noise at matched variance understates switching about tenfold. Later noise studies that read fates over long windows need coloured noise or an mRNA step.
- **L6, L8 and L10** hold as stated. Weaker noise means fewer switches. More gain spread never raises switching at Ω25. Every white batch keeps P24 ≥ 0.999.
- **L9 fails.** The N fraction moves by more than 0.05 between t = 200 and 600 (mean 0.068). See the post hoc explanation below.

## Reported only

- **Rates in physical time** (published kinetics, Ω25, CV 0.15):
  - White noise: 0.0117 per 100 units, about 0.08% of cells per day, a mean label lifetime of about 8,500 units.
  - Coloured noise: 0.160 (90% interval 0.148–0.172), about 1.2% per day, a mean label lifetime of about 630 units (roughly 3 months at the 3.3 h clock).
  - Either way, a fate formed by the late blastocyst would very rarely change within the embryo's remaining day.
- **Zero-switch points:** none at Ω100, CV 0.15 and 0.30 had 0 switches (90% upper bound 0.0010 per 100 units).
- **Direction of switches:**
  - Coloured noise is symmetric: 248/242, 65/61 and 132/135 N→G/G→N.
  - Under white noise, Kin2 x0.5 and vsn1 x2 drift one way, mostly N→G (Kin2 Ω50 CV 0: 16/0; Kin2 Ω100 CV 0: 16/0; vsn1 Ω50 CV 0: 20/0; vsn1 Ω100: 8/0).
- **Composition:** vsn1 x2 settles G-rich (N 0.19–0.29 at t = 600), as before. Published kinetics end near N 0.45–0.52, G 0.35–0.47.
- **Coexpressing cells persist with noise on.** At t = 600, 15% of cells in published kinetics at Ω25 CV 0.15 are coexpressing, falling to 1–4% at Ω100.
- **Formation:** every batch forms both groups (formed = 1.00). Without gain spread at Ω100, formation is slow (median 75 units), and some cells are still unresolved at t = 200.
- **Fine against coarse:** switch counts agree within 2 in every batch.

## Post hoc (after the outcome; explains L9, changes no item)

Script and output: `archive/study-launches/2026-11-25-lasting-fates/run/posthoc_dN_decomposition.{py,txt}`.

- **dN is not a switching measure.** It counts the N *class*, and with 16 cells one cell is 0.0625, so dN ≤ 0.05 needs most histories to have exactly the same number of N-class cells at t = 200 and 600.
- In published kinetics at Ω25 CV 0.15, 13 of 48 histories have no net change and 23 differ by one cell.
- **Class churn, not label switching, drives it.** Between t = 200 and 600:
  - 77 N↔coexpressing transitions and 115 G↔coexpressing transitions;
  - only 21 direct N↔G class changes.
- So cells keep their label but move in and out of coexpression. This is the same distinction as commitment-speed-v1 ("loss of coexpression ≠ commitment"), seen here as continuing churn.
- **The L9 line was mis-specified by me** against the 16-cell granularity and the class definition. The pilot recorded only end fractions, not dN, so it could not show this. It stays a failure.
- At Ω100 CV 0 (dN 0.069), the cause is different: late resolution of cells still unresolved at t = 200 (47 of them become N and 103 become G), not switching.

## Limits

- One 16-cell shared-pool circuit with fixed kinetics after t = 0. No division, mechanics or spatial ligand.
- Ω and gain spread come from a desk calibration (`noise_strength_calibration.md`).
- The coloured arm is a variance-matched stand-in for an mRNA step, not a mechanistic model. Its slow noise holds off-state levels at zero, which shows as the reported 0.227 hit fraction.
- The window starts at t = 200, about 28 days at the 3.3 h clock, well past the embryo. The P24 readout is the part that bears on the late blastocyst.
- Labels carry through coexpression, so "fates last" means labels last. Cells still move in and out of coexpression throughout.
- Not used: late Saiz data, NG-1/3 arrays, NG-6, embryo movies.

## What this changes

- Maintenance under continuous noise is not the gap for the published circuit, under white or coloured noise, within a day.
- The coloured result matters for any long-window question: white noise underestimates switching about tenfold at matched variance.
- The remaining identity gaps are commitment (commitment-speed-v1: none within 24 h) and the mapping to data, not holding a formed fate.
