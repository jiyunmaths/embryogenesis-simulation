# Why the last tests taught us little, and the one thing the equations already say

Written 18 December 2026 by Claude, after the user said the last tests wasted a lot of time. Desk work only:
no runs. Script and output in the folder of the same name.

## The finding

The frozen circuit splits a population into two fates **only when the uniform state is unstable**, and that
instability is lost below a sharp threshold in the signal.

| Secretion dose × gain | Uniform state N | G | Slope of the one-cell map | Splits into two fates? | Mixtures the dose could hold (NANOG fraction) |
|---|---|---|---|---|---|
| 1.00 | 4.23 | 0.224 | 2.19 | yes | 0.16–0.68 |
| 0.80 | 6.28 | 0.124 | 1.45 | yes | 0.22–0.85 |
| 0.70 | 7.39 | 0.093 | 1.02 | just | 0.26–0.97 |
| **0.694** | | | **1.00** | **threshold** | |
| 0.60 | 8.39 | 0.071 | 0.64 | no | 0.31–1.00 |
| 0.50 | 9.15 | 0.054 | 0.34 | no | 0.38–1.00 |

- **At half dose the mixed states still exist** (38–100% NANOG) and are stable. Nothing reaches them, because
  the uniform state the embryo starts from is itself stable. The cells stay where they start, all NANOG-high.
- The threshold is on the **product** of dose and the gain switch, so with the frozen gain 1.15 the dose
  threshold is 0.60. A half dose is 17% below it, not at the edge.
- This is a cliff, not a dose–response curve. The circuit has no graded response to gene dose at all.

## What it explains

One calculation accounts for three failures that cost about two days of runs:

1. **Half Fgf4 gives the knockout phenotype** (`half-dose-v1`, 42 GPU-run-hours). Forced: dose 0.5 is below the
   threshold. The one-cell map I wrote before registering the study already contained this; I did not draw the
   threshold, so I ran the study anyway.
2. **Fates are too synchronous and form a stage too early** (`saiz-coupled-calibration-v1`,
   `coupled-lead-step-convergence-v1` item S11). Every cell leaves the same unstable state at the same time,
   because departure is driven by an instability shared by all cells rather than by anything cell-specific.
3. **No commitment, and fates revert when exchange stops** (`fate-response-v1`, `commitment-speed-v1`). The split
   is a property of the present signal, not of history. The commitment memory was added on top to supply what the
   circuit lacks.

It also says why the embryo comparison keeps missing in the same direction: in the embryo every inner cell is
double-positive and then resolves. In this circuit the double-positive state **is the unstable middle branch** —
a transit, not a resting state. At the wild-type dose its GATA6 value is 0.224, which is exactly the GATA6-high
threshold, so the co-expression the model shows is marginal by construction.

## What was wasted, and the rule I should have applied

- `half-dose-v1`: forced by a calculation that takes a minute.
- Codex's three cavity deflation studies: my own studies of 7 December had already shown the cavity is a shared
  reservoir that cannot enrich signal, so a size change could not reach fate.
- The late-litter contest: a no-effect forecast scores about as well as any of the three models, so the data
  cannot separate them whatever is run.

The rule, now saved: before registering a 3D study, write the cheap prediction first and skip the run if it
decides the outcome; check the data can tell models apart; do not test a mechanism the model does not contain.

## What I recommend next

**Do not run anything in 3D yet.** The next question is answerable at the desk in hours:

> Can any circuit of the published family hold a **stable** double-positive state and give a **graded** response
> to gene dose, and what does that cost?

The circuit here is an adaptation of Saiz 2020 Appendix A1–A3, a comparator with no GATA6 self-activation. The
other published models of the same decision (Bessonnard 2014, De Mot 2016) add GATA6 self-activation and explicit
mutual repression, which makes the double-positive state a genuine attractor so that signal level shifts the
proportions instead of switching them. Neither paper has been read here.

The screen would ask of each candidate structure, with no fitting to our targets:
1. a stable double-positive state at the wild-type dose, with both markers well above threshold;
2. about 50:50 at the wild-type dose;
3. 40–60% of the primitive-endoderm share kept at half dose (Kang 2013);
4. reduced and delayed primitive endoderm at half GATA6 (Schrode 2014);
5. no primitive endoderm at either zero dose.

If no structure in the family does all five, we learn that for free and the identity objective needs rethinking.
If one does, we have a target and a reason for every term before any run, and then **one** registered 3D test with
three arms settles it.

**Two things to stop.** The cavity-to-fate line is closed until the model has a mechanism by which cavity size
reaches a cell. History 1504 of the replication should stay failed.

**One thing for the user to decide.** The FGF4 addition and release data are closed by your decision. A dose
series of added signal is the one experiment that measures gradedness directly, which is exactly what the model
now predicts it lacks. Opening it would test this prediction against data rather than against structure.

## Correction, 18 December (later)

The desk screen (`reviews/2026-12-18-claude-circuit-screen.md`) refutes the repair proposed above. The
Bessonnard circuit has a stable double-positive state and still gives no primitive endoderm at half Fgf4. What
sets the dose response is a pre-existing cell-to-cell spread in the signal each cell reads (about 5% or more);
the 3D model has 0.3–1%. The threshold calculation above stands.
